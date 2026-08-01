@tool
extends Node3D
class_name Fluid3D

signal selection_changed(particle_idx: int)


@export var tool:bool = false
@export var debug:bool = false

enum PlayState { PLAYING, PAUSED }
var play_state: PlayState = PlayState.PLAYING
var queued_step_count: int = 0

@export var physics_hz: int = 60
@export var enable_interpolation: bool = true
enum SubstepMode { PERFORMANCE, QUALITY }
@export var substep_mode: SubstepMode = SubstepMode.PERFORMANCE
@export var min_fps: float = 30.0           # QUALITY mode: target FPS floor
@export var velocity_limit: float = 10.0    # CFL: max particle speed
@export var cfl_safety: float = 0.4         # 0-1, lower = more stable
@export var max_substeps: int = 32          # hard ceiling — prevents death spirals
@export var min_delta_fps: float = 15.0     # absolute floor; below this we slow-mo
@export var quality_budget_fraction: float = 0.8  # leave headroom for rendering
var avg_step_time_sec: float = 0.001 # measured cost of a single sim step, EWMA-smoothed

var rng := RandomNumberGenerator.new()

#Sim states------------------------
# dense arrays
var positions: PackedVector3Array = []
var velocities: PackedVector3Array = []
var densities: PackedFloat32Array = []
var particle_cells: PackedInt32Array = []
var prev_positions: PackedVector3Array = []
var xsph_velocity_correction: PackedVector3Array = []
var selected_neighbor_ids: Array = []
#spactial hash
var hashParticles=[]
#sparse arrays
var neighbor_indices: PackedInt32Array = []
var neighbor_offsets: PackedInt32Array = []
#visual array
var allParticles:Array[Particle3D]=[]

var num_of_particles:int=0

# Interactions
var interaction_queue: Array = []
var selectedParticleIDX:int=-1
var last_selected_idx: int = -1
var attract_repulse_distance: float = 0.0
var _last_viz_target: Vector3 = Vector3.INF
var _last_viz_radius: float = -1.0
var _last_viz_mode: bool = false
var interactData=[false,true,0,Vector3(0,0,0),80,1.5]
enum InteractionType {
	SELECT_AT_RAY,       # user clicked to select — provide ray origin + direction
	CLEAR_SELECTION,     # user clicked empty space
	ATTRACT_REPULSE_START, # user clicked to attract/repulse — provide ray origin + direction
	ATTRACT_REPULSE_UPDATE,  # mouse position/direction changed while held - provide ray origin + direction
	ATTRACT_REPULSE_STOP,    # mouse released
}


@export var order_of_inacuracy= 27
var dampMultiplier:float = 0.9
var target_density:float = 1.5
var pressureMultiplier:float = 14
var viscocityStrength:float = 0.01
var target_viscosity:float = 1
var smoothing_rad_mult:float = 4
var density_EWMA:float = 0
var alpha_EWMA:float = 0.7
var beta_EWMA:float = 1-alpha_EWMA

var populatedGrid=null

var EffectiveGridPositions

var gravConstant:float = 9.81

# Fluid Physics Math---------------------
const Water_grams_per_mole= 18.02
const grams_per_liter_Water= 1000.0
const mole_per_liter_Water = grams_per_liter_Water/Water_grams_per_mole
const CubicMeter_per_liter_Water = 0.001
const mole_per_CubicMeter_Water = mole_per_liter_Water / CubicMeter_per_liter_Water
@warning_ignore("narrowing_conversion")
const Avagadros_Number_powers:int = pow(10,18)
@warning_ignore("narrowing_conversion")
const Avagadros_Number_accuratepart:int = 6.02*pow(10,5)
const molecules_per_CubicMeter_accuratepart= mole_per_CubicMeter_Water*Avagadros_Number_accuratepart

const CubicCentimeter_per_molecule_powers=pow(10,-18)
const CubicCentimeter_per_molecule_accuratepart= 2.989*pow(10,-5)
const CubicMeter_per_centimeter=pow(10,-6)
const CubicMeter_per_molecule_accuratepart= CubicMeter_per_centimeter * CubicCentimeter_per_molecule_accuratepart
const CubicMeter_per_molecule_powers= CubicMeter_per_centimeter * CubicCentimeter_per_molecule_powers

const space_between_molecules= 0.29*pow(10,-9)



var inacuracy_multiplier = max(pow(10,(25-18)), pow(10,min(order_of_inacuracy-18,18)))

@warning_ignore("narrowing_conversion")
var inacurate_molecules_per_CubicMeter:int = pow(inacuracy_multiplier,-1) * molecules_per_CubicMeter_accuratepart
var inacurate_CubicMeter_per_molecule = pow(inacuracy_multiplier, 1) * CubicMeter_per_molecule_accuratepart

var inacurate_space_between_molecules= inacuracy_multiplier * space_between_molecules
var inacurate_radius:float = snapped(pow((inacurate_CubicMeter_per_molecule * (3.0/(4.0*PI))), 1.0/3.0), 0.0001)


var smoothing_radius:float = inacurate_radius * smoothing_rad_mult


#visual loading
var boundary_dim=Vector3(4.6,1.8,4.6)
var boundary_pos=Vector3(Vector3(0,0.1,0))
var fluidType:= preload("res://materials/water.tres")
var materialType := preload("res://materials/PhysicsWater.tres")
var mesh_instance_arrows
var mesh_instance_spheres
var mesh_instance_debug_arrow

#debug
var _overlap_events: int = 0
var _max_xsph_correction: float = 0.0
var _max_xsph_particle: int = -1
# Track state per particle for change detection
var _prev_speeds: PackedFloat32Array = []


# Hashing functions ==============
func _get_cached_neighbors(i: int) -> Array:
	if neighbor_offsets.size() <= i + 1:
		return _compute_neighbors(i)
	var result = []
	for k in range(neighbor_offsets[i], neighbor_offsets[i + 1]):
		result.append(neighbor_indices[k])
	return result


func _compute_neighbors(i: int) -> Array:
	# Fallback for cases where CSR isn't ready yet
	var neighbors = []
	var pi = positions[i]
	for offset in EffectiveGridPositions:
		var h = HashPosition(offset + pi)
		if h < hashParticles.size():
			for pid in hashParticles[h]:
				if pid != i and not neighbors.has(pid):
					neighbors.append(pid)
	return neighbors


func HashPosition(Position:Vector3):
	var CellX:int=abs(int(Position.x/smoothing_radius))
	var CellY:int=abs(int(Position.y/smoothing_radius))
	var CellZ:int=abs(int(Position.z/smoothing_radius))
	var mod = int(Position.x < 0) + int(Position.y < 0) * 2 + int(Position.z < 0) * 4
	var HashValue=(((CellX*9737333)+(CellY*32479)+(CellZ*481899))%(8*num_of_particles))+mod
	return HashValue
	
func reHash():
	for bucket in hashParticles:
		bucket.clear()
	for i in num_of_particles:
		var h = HashPosition(positions[i])
		particle_cells[i] = h
		hashParticles[h].append(i)


func _build_neighbor_lists():
	var estimated_neighbors_per_particle = 64
	neighbor_indices.resize(num_of_particles * estimated_neighbors_per_particle)
	var write_head = 0
	var rad_sq = smoothing_radius * smoothing_radius
	for i in num_of_particles:
		var pi = positions[i]
		neighbor_offsets[i] = write_head
		for offset in EffectiveGridPositions:
			var h = HashPosition(pi + offset)
			if h >= hashParticles.size(): continue
			var bucket = hashParticles[h]
			for j in bucket:
				if j == i: continue
				var d_sq = pi.distance_squared_to(positions[j])
				if d_sq < rad_sq:
					if write_head >= neighbor_indices.size():
						neighbor_indices.resize(neighbor_indices.size() * 2)
					neighbor_indices[write_head] = j
					write_head += 1		
	neighbor_offsets[num_of_particles] = write_head
	neighbor_indices.resize(write_head)


# Called when the node enters the scene tree for the first time.
func _ready():
	Engine.physics_ticks_per_second = physics_hz
	print(molecules_per_CubicMeter_accuratepart)
	print(CubicMeter_per_molecule_accuratepart)
	
	print(inacuracy_multiplier," " ,order_of_inacuracy)
	
	print(inacurate_molecules_per_CubicMeter)
	print(inacurate_CubicMeter_per_molecule)
	print(pow(inacurate_CubicMeter_per_molecule,-1))
	print(inacurate_radius)
	print("smoothing radius ",smoothing_radius)
	
	print()
	print((1.8-inacurate_radius)/2)
	EffectiveGridPositions=[
		#slice left slice: -y axis
			Vector3(smoothing_radius,-smoothing_radius,smoothing_radius), Vector3(0,-smoothing_radius,smoothing_radius), Vector3(-smoothing_radius,-smoothing_radius,smoothing_radius),
			Vector3(smoothing_radius,-smoothing_radius,0),                Vector3(0,-smoothing_radius,0),                Vector3(-smoothing_radius,-smoothing_radius,0),
			Vector3(smoothing_radius,-smoothing_radius,-smoothing_radius), Vector3(0,-smoothing_radius,-smoothing_radius), Vector3(-smoothing_radius,-smoothing_radius,-smoothing_radius),
		#slice middle: on xz axes
			Vector3(smoothing_radius,0,smoothing_radius),                  Vector3(0,0,smoothing_radius),                 Vector3(-smoothing_radius,0,smoothing_radius),
			Vector3(smoothing_radius,0,0),                                 Vector3(0,0,0),                                Vector3(-smoothing_radius,0,0),
			Vector3(smoothing_radius,0,-smoothing_radius),                  Vector3(0,0,-smoothing_radius),                 Vector3(-smoothing_radius,0,-smoothing_radius),
		#slice right: +y axis		
			Vector3(smoothing_radius,smoothing_radius,smoothing_radius),   Vector3(0,smoothing_radius,smoothing_radius),  Vector3(-smoothing_radius,smoothing_radius,smoothing_radius),
			Vector3(smoothing_radius,smoothing_radius,0),                  Vector3(0,smoothing_radius,0),                 Vector3(-smoothing_radius,smoothing_radius,0),
			Vector3(smoothing_radius,smoothing_radius,-smoothing_radius),   Vector3(0,smoothing_radius,-smoothing_radius),  Vector3(-smoothing_radius,smoothing_radius,-smoothing_radius)
			]
	_generate_water(boundary_dim.x, boundary_dim.z, boundary_dim.y, boundary_pos)
	mesh_instance_arrows= MeshInstance3D.new()
	add_child(mesh_instance_arrows)
	mesh_instance_spheres = MeshInstance3D.new()
	add_child(mesh_instance_spheres)
	mesh_instance_debug_arrow = MeshInstance3D.new()
	add_child(mesh_instance_debug_arrow)
#	print("MeshInstance3D initialized and added as child: ", mesh_instance_spheres)
	pass 

func _generate_water(l, w, h, _position):
	# Keep the original volume-based particle count
	var volume: int = (l * w * h) / 6
	num_of_particles = volume * inacurate_molecules_per_CubicMeter
	print(num_of_particles)
	
	# Derive uniform grid spacing that fits num_of_particles into the box
	var total_volume = l * w * h
	var spacing = pow(total_volume / num_of_particles, 1.0 / 3.0)
	
	# How many cells per axis at that spacing
	var count_x = int(l / spacing)
	var count_y = int(h / spacing)   # note: h is height (y-axis in the sim)
	var count_z = int(w / spacing)
	
	# Grid count is likely a bit less than num_of_particles due to floor().
	# Distribute the remainder randomly at the top of the fluid.
	var grid_count = count_x * count_y * count_z
	var remainder = num_of_particles - grid_count
	print("grid: %dx%dx%d = %d, remainder placed randomly: %d" % [count_x, count_y, count_z, grid_count, remainder])
	
	# Resize all arrays to the ACTUAL particle count
	positions.resize(num_of_particles)
	velocities.resize(num_of_particles)
	densities.resize(num_of_particles)
	particle_cells.resize(num_of_particles)
	prev_positions.resize(num_of_particles)
	xsph_velocity_correction.resize(num_of_particles)
	_prev_speeds.resize(num_of_particles)
	
	hashParticles.resize(8 * num_of_particles + 8)
	for i in hashParticles.size():
		hashParticles[i] = PackedInt32Array()
	neighbor_offsets.resize(num_of_particles + 1)
	
	var Fowner = get_tree().edited_scene_root
	# Corner of the box, offset inward by inacurate_radius so particles don't spawn in walls
	var start_corner = _position - Vector3(l, h, w) * 0.5 + Vector3.ONE * inacurate_radius
	var usable_dims = Vector3(l, h, w) - Vector3.ONE * (2 * inacurate_radius)
	
	# Actual spacing (based on int-rounded counts) so particles fill the box
	var actual_spacing = Vector3(
		usable_dims.x / max(count_x - 1, 1),
		usable_dims.y / max(count_y - 1, 1),
		usable_dims.z / max(count_z - 1, 1)
	)
	
	var jitter = inacurate_radius * 0.05   # tiny jitter to break symmetry
	var idx = 0
	
	# Place the grid particles
	for ix in count_x:
		for iy in count_y:
			for iz in count_z:
				var p = start_corner + Vector3(ix, iy, iz) * actual_spacing
				p += Vector3(
					rng.randf_range(-jitter, jitter),
					rng.randf_range(-jitter, jitter),
					rng.randf_range(-jitter, jitter)
				)
				positions[idx] = p
				var cur = Particle3D.create(p, inacurate_radius, fluidType, boundary_dim, boundary_pos, dampMultiplier, Fowner, idx)
				allParticles.append(cur)
				allParticles[idx].owner = Fowner
				add_child(cur)
				idx += 1
	
	# Place the remainder randomly at the top of the fluid volume
	var top_edge = _position + Vector3(0, h * 0.5, 0)
	for _r in remainder:
		var p = Vector3(
			top_edge.x + rng.randf_range(-l * 0.5 + inacurate_radius, l * 0.5 - inacurate_radius),
			top_edge.y - rng.randf_range(inacurate_radius, actual_spacing.y),
			top_edge.z + rng.randf_range(-w * 0.5 + inacurate_radius, w * 0.5 - inacurate_radius)
		)
		positions[idx] = p
		var cur = Particle3D.create(p, inacurate_radius, fluidType, boundary_dim, boundary_pos, dampMultiplier, Fowner, idx)
		allParticles.append(cur)
		allParticles[idx].owner = Fowner
		add_child(cur)
		idx += 1

func handle_bounds(i: int, l, w, h, _position):
	var pos = positions[i]
	var vel = velocities[i]
	var relative_pos = pos - _position
	var limits = Vector3(l * 0.5, h * 0.5, w * 0.5) - Vector3.ONE * inacurate_radius
	
	for axis in 3:
		if axis != 1 and relative_pos[axis] > limits[axis]:
			var penetration = relative_pos[axis] - limits[axis]
			pos[axis] = _position[axis] + limits[axis] - penetration
			vel[axis] *= -dampMultiplier
		elif relative_pos[axis] < -limits[axis]:
			var penetration = -limits[axis] - relative_pos[axis]
			pos[axis] = _position[axis] - limits[axis] + penetration
			vel[axis] *= -dampMultiplier
	
	positions[i] = pos
	velocities[i] = vel

func _get_neighbor_ids(particle: Particle3D):
	var neighbors = []
	for offset in EffectiveGridPositions:
		var h = HashPosition(offset + particle.global_position)
		if h < hashParticles.size():
			for pid in hashParticles[h]:
				if pid != particle.id and not neighbors.has(pid):
					neighbors.append(pid)
	return neighbors


#smoothing functions ---------------------
func _smoothing_function(radius:float, distance:float):
	distance/=radius
	radius=1
	var volume = (PI*pow(radius,5))/10.0
	var value = max(0,radius-distance)
	return pow(value,3)/volume

func _smoothing_function2(radius:float, distance:float):
	if distance >=radius: return 0
	var volume = (PI*pow(radius,4))/6.0
	var value = max(0,radius-distance)
	return pow(value,2)/volume

func _smoothing_function_derivative(radius:float,distance:float):
	if distance >=radius: return 0
	distance/=radius
	radius=1
	var difference = max(0,radius - distance)
	var scalar = -30/ (PI * pow(radius,5))
	return scalar * pow(difference,2)
	
func _smoothing_function_derivative2(radius:float, distance:float):
	if distance >=radius: return 0
	var difference = max(0,radius - distance)
	var scalar = -12/ (PI * pow(radius,4))
	return scalar * pow(difference,1)

func viscosity_smoothing_function(distance: float, radius: float) -> float:
	if distance >= radius: return 0.0
	return 45.0 / (PI * pow(radius, 6)) * (radius - distance)
	

# Fluid Equation Helpers
func _Desnity_to_Pressure(density:float):
	var Density_error= (density-target_density)/target_density
	var pressure = Density_error * pressureMultiplier
	return max(pressure, 0.0)

func _Shared_Pressure(DensityA:float, DensityB:float):
	var pressureA= _Desnity_to_Pressure(DensityA)
	var pressureB= _Desnity_to_Pressure(DensityB)
	return (pressureA+pressureB)/2

				
# Discrete Fluid Equations ------------------
func Calculate_Density(i: int) -> float:
	var density: float = 0.0
	var pi = positions[i]
	const mass: float = 1.0
	
	density += mass * _smoothing_function2(smoothing_radius, 0.0)
	
	var start = neighbor_offsets[i]
	var end = neighbor_offsets[i + 1]
	for neighborIndex in range(start, end):
		var d = pi.distance_to(positions[neighbor_indices[neighborIndex]])
		density += mass * _smoothing_function2(smoothing_radius, d)
	return density

func Calculate_Pressure(i: int) -> Vector3:
	var force = Vector3.ZERO
	var pi = positions[i]
	var di = densities[i]
	const mass: float = 1.0
	var start = neighbor_offsets[i]
	var end = neighbor_offsets[i + 1]
	for k in range(start, end):
		var j = neighbor_indices[k]
		var pj = positions[j]
		
		#distance and direction
		var diff = pj - pi
		var d = diff.length()
		var d_safe = max(d, smoothing_radius * 0.01)
		var direction: Vector3
		if d > 0.0001:
			direction = diff / d
		else:
			direction = Vector3(randf() - 0.5, randf() - 0.5, randf() - 0.5).normalized()
		
		var slope = _smoothing_function_derivative2(smoothing_radius, d_safe)
		var dj = max(densities[j], 0.0001)
		var shared = _Shared_Pressure(dj, di)
		force += shared * direction * slope * mass / dj
	return force

func Calculate_Viscosity_Force(i: int) -> Vector3:
	var force = Vector3.ZERO
	var pi = positions[i]
	var vi = velocities[i]
	
	var start = neighbor_offsets[i]
	var end = neighbor_offsets[i + 1]
	for k in range(start, end):
		var j = neighbor_indices[k]
		var d = pi.distance_to(positions[j])
		force += (velocities[j] - vi) * viscosity_smoothing_function(d, smoothing_radius)
	return force * viscocityStrength


func _apply_xsph(dt: float):
	var epsilon = 0.3
	var density_floor = target_density * 0.1   # matches pressure floor
	
	for i in num_of_particles:
		var correction = Vector3.ZERO
		var pi = positions[i]
		var vi = velocities[i]
		var start = neighbor_offsets[i]
		var end = neighbor_offsets[i + 1]
		for k in range(start, end):
			var j = neighbor_indices[k]
			var d = pi.distance_to(positions[j])
			var w = _smoothing_function2(smoothing_radius, d)
			var dj = max(densities[j], density_floor)
			correction += (velocities[j] - vi) * w / dj
		xsph_velocity_correction[i] = correction * epsilon
		var max_correction = velocity_limit * 0.5   # never more than half the velocity limit
		var correction_mag_sq = xsph_velocity_correction[i].length_squared()
		if correction_mag_sq > max_correction * max_correction:
			xsph_velocity_correction[i] = xsph_velocity_correction[i] * (max_correction / sqrt(correction_mag_sq))
		var mag = xsph_velocity_correction[i].length()
		if mag > _max_xsph_correction:
			_max_xsph_correction = mag
			_max_xsph_particle = i

var avDens: float = 0.0
var physics_tick_count: int = 0
func _physics_process(delta):
	# delta is CONSTANT here — always 1.0 / physics_hz. No jitter.
	if not (tool or not Engine.is_editor_hint()): return
	if len(hashParticles) == 0: return
	physics_tick_count += 1
	var sub_delta: float
	var substeps: int
	
	if play_state == PlayState.PLAYING:
		var stability_dt = cfl_safety * smoothing_radius / max(velocity_limit, 0.001)
		var substeps_for_stability: int = int(ceil(delta / stability_dt))
		
		match substep_mode:
			SubstepMode.PERFORMANCE:
				substeps = substeps_for_stability
			SubstepMode.QUALITY:
				var frame_budget = quality_budget_fraction / min_fps
				var substeps_for_fps: int = int(floor(frame_budget / max(avg_step_time_sec, 0.0001)))
				substeps = max(substeps_for_stability, substeps_for_fps)
		
		substeps = clamp(substeps, 1, max_substeps)
		sub_delta = delta / substeps
	else:
		# Paused
		if queued_step_count == 0:
			return
		substeps = queued_step_count
		queued_step_count = 0
		sub_delta = cfl_safety * smoothing_radius / max(velocity_limit, 0.001)
	
	# Save state BEFORE the sim advances — needed for interpolation
	if prev_positions.size() != positions.size():
		prev_positions.resize(positions.size())
	for i in num_of_particles:
		prev_positions[i] = positions[i]
	
	for i in substeps:
		var t0 = Time.get_ticks_usec()
		_simulation_step(sub_delta)
		var elapsed = (Time.get_ticks_usec() - t0) / 1_000_000.0
		avg_step_time_sec = 0.1 * elapsed + 0.9 * avg_step_time_sec


func _process(_delta):
	# Runs every render frame, may run more/less often than _physics_process.
	# Only responsible for visuals — never touches sim state.
	if not (tool or not Engine.is_editor_hint()): return
	if len(positions) == 0: return
	if Engine.get_process_frames() % 60 == 0:
		if _max_xsph_particle != -1:
			var i = _max_xsph_particle
			var neighbor_count = neighbor_offsets[i+1] - neighbor_offsets[i]
			print("max xsph: %.3f  particle=%d  density=%.3f  speed=%.3f  neighbors=%d" % [
				_max_xsph_correction, i, densities[i], velocities[i].length(), neighbor_count
			])
		_max_xsph_correction = 0.0
		_max_xsph_particle = -1
		var min_n = 999999
		var max_n = 0
		var total = 0
		for i in num_of_particles:
			var n = neighbor_offsets[i+1] - neighbor_offsets[i]
			min_n = min(min_n, n)
			max_n = max(max_n, n)
			total += n
		print("neighbors: min=%d avg=%.1f max=%d" % [min_n, float(total) / num_of_particles, max_n])
	_sync_visuals_interpolated()
	_update_selection_visuals()
	_update_interact_visualization()
	
	if debug:
		_draw_velocity_arrows()
		highlight_first_populated_grid()



# Given dt, advance the simulation by dt time
func _simulation_step(dt: float):
	_process_interaction_queue(dt)
	reHash()
	_build_neighbor_lists()

	# Density pass
	avDens = 0.0
	for i in num_of_particles:
		densities[i] = Calculate_Density(i)
		avDens += densities[i]
	avDens /= num_of_particles
	density_EWMA = beta_EWMA * avDens + alpha_EWMA * density_EWMA

	# Pressure pass
	for i in num_of_particles:
		if densities[i] > 0:
			var pressureForce = Calculate_Pressure(i)
			var safe_density = max(densities[i], target_density * 0.1)
			velocities[i] += pressureForce / safe_density * dt

	# Viscosity pass
	for i in num_of_particles:
		if densities[i] > 0:
			var viscosityForce = Calculate_Viscosity_Force(i)
			var safe_density = max(densities[i], target_density * 0.1)
			velocities[i] += viscosityForce / safe_density * dt
	
	_apply_xsph(dt)
	
	# Velocity clamp
	for i in num_of_particles:
		var v = velocities[i]
		var speed_sq = v.length_squared()
		if speed_sq > velocity_limit * velocity_limit:
			velocities[i] = v * (velocity_limit / sqrt(speed_sq))
	
	# Interactions
	attract_repulse_particles(dt)

	# movement actuation
	var grav_step = Vector3.DOWN * gravConstant * dt
	for i in num_of_particles:
		handle_bounds(i, boundary_dim.x, boundary_dim.z, boundary_dim.y, boundary_pos)
		velocities[i] += grav_step
		positions[i] += (velocities[i] + xsph_velocity_correction[i]) * dt
	for i in num_of_particles:
		var current_speed = velocities[i].length()
		var speed_delta = current_speed - _prev_speeds[i]
		# Flag particles whose speed jumped a lot in one step
		if speed_delta > 1.5 and velocities[i].y > 2.0:  # gained speed AND moving up
			var nc = neighbor_offsets[i+1] - neighbor_offsets[i]
			print("SPIKE particle=%d prev_speed=%.2f new_speed=%.2f vel=%s pos=%s density=%.3f neighbors=%d" % [
				i, _prev_speeds[i], current_speed, velocities[i], positions[i], densities[i], nc
			])
		_prev_speeds[i] = current_speed

#Visual Updates
func _update_interact_visualization():
	if not interactData[0]:
		# Only clear if we were showing something
		if _last_viz_radius >= 0:
			clear_visualization()
			_last_viz_radius = -1.0
		return
	
	var target: Vector3 = interactData[3]
	var radius: float = smoothing_radius * interactData[5]
	var mode: bool = interactData[1]
	
	# Only regenerate mesh if something visible changed
	if target == _last_viz_target and radius == _last_viz_radius and mode == _last_viz_mode:
		return
	
	visuallizeInteract(target, mode, radius)
	_last_viz_target = target
	_last_viz_radius = radius
	_last_viz_mode = mode

func _update_selection_visuals():
	# Clear previously selected particle if selection changed or was cleared
	if last_selected_idx != -1 and last_selected_idx != selectedParticleIDX:
		allParticles[last_selected_idx].set_highlight_state(Particle3D.HighlightState.NORMAL)
	
	if selectedParticleIDX == -1:
		for nid in selected_neighbor_ids:
			allParticles[nid].set_highlight_state(Particle3D.HighlightState.NORMAL)
		selected_neighbor_ids.clear()
		last_selected_idx = -1
		return
	
	var current_neighbors = _get_cached_neighbors(selectedParticleIDX)
	
	for old_nid in selected_neighbor_ids:
		if old_nid not in current_neighbors and old_nid != selectedParticleIDX:
			allParticles[old_nid].set_highlight_state(Particle3D.HighlightState.NORMAL)
	
	for new_nid in current_neighbors:
		if new_nid != selectedParticleIDX:
			allParticles[new_nid].set_highlight_state(Particle3D.HighlightState.NEIGHBOR)
	
	allParticles[selectedParticleIDX].set_highlight_state(Particle3D.HighlightState.SELECTED)
	
	selected_neighbor_ids = current_neighbors
	last_selected_idx = selectedParticleIDX

func _sync_visuals():
	for i in num_of_particles:
		allParticles[i].global_position = positions[i]

func _sync_visuals_interpolated():
	if not enable_interpolation or prev_positions.size() != positions.size() or play_state == PlayState.PAUSED:
		for i in num_of_particles:
			allParticles[i].global_position = positions[i]
		return
	
	var t = Engine.get_physics_interpolation_fraction()
	for i in num_of_particles:
		allParticles[i].global_position = prev_positions[i].lerp(positions[i], t)

# ======= Interactions =============
func _process_interaction_queue(dt: float):
	for interaction in interaction_queue:
		match interaction.type:
			InteractionType.SELECT_AT_RAY:
				_handle_select_at_ray(interaction.ray_origin, interaction.ray_dir)
			InteractionType.CLEAR_SELECTION:
				selectedParticleIDX = -1
			InteractionType.ATTRACT_REPULSE_START:
				_handle_attract_repulse_start(interaction.ray_origin, interaction.ray_dir, interaction.attract)
			InteractionType.ATTRACT_REPULSE_UPDATE:
				_handle_attract_repulse_update(interaction.ray_origin, interaction.ray_dir)
			InteractionType.ATTRACT_REPULSE_STOP:
				interactData[0] = false
	interaction_queue.clear()
	
	if interactData[0]:
		attract_repulse_particles(dt)

func _handle_attract_repulse_start(origin: Vector3, dir: Vector3, attract: bool):
	var idx = _find_closest_particle_to_ray(origin, dir)
	if idx != -1:
		attract_repulse_distance = positions[idx].distance_to(origin)
	else:
		attract_repulse_distance = 5.0   # fallback when ray misses
	interactData[0] = true
	interactData[1] = attract
	interactData[3] = origin + (-dir) * attract_repulse_distance

func _handle_attract_repulse_update(origin: Vector3, dir: Vector3):
	if not interactData[0]: return
	interactData[3] = origin + (-dir) * attract_repulse_distance

func attract_repulse_particles(dt: float):
	if not interactData[0]: return
	var target: Vector3 = interactData[3]
	var radius: float = smoothing_radius * interactData[5]
	var radius_sq: float = radius * radius
	var force_magnitude: float = interactData[4]
	var is_attract: bool = interactData[1]
	if not is_attract:
		force_magnitude = -force_magnitude
	var cell_range: int = int(ceil(radius / smoothing_radius))
	var checked_buckets: Dictionary = {}
	for dx in range(-cell_range, cell_range + 1):
		for dy in range(-cell_range, cell_range + 1):
			for dz in range(-cell_range, cell_range + 1):
				var offset = Vector3(dx, dy, dz) * smoothing_radius
				var h = HashPosition(target + offset)
				if h in checked_buckets: continue
				if h >= hashParticles.size(): continue
				checked_buckets[h] = true
				for pid in hashParticles[h]:
					var diff = target - positions[pid]
					var d_sq = diff.length_squared()
					if d_sq >= radius_sq or d_sq < 0.00000001: continue
					var d = sqrt(d_sq)
					var t = d / radius
					# Sharp-plateau falloff
					var falloff: float
					if t < 0.7:
						falloff = 1.0
					else:
						falloff = 1.0 - smoothstep(0.7, 1.0, t)
					# as local density grows, attract force weakens
					if is_attract:
						var density_ratio = densities[pid] / target_density
						falloff *= clamp(2.0 - density_ratio, 0.0, 1.0)
					var acceleration = force_magnitude * falloff * (diff / d)
					velocities[pid] += acceleration * dt

func _find_closest_particle_to_ray(origin: Vector3, dir: Vector3) -> int:
	var closest_idx: int = -1
	var closest_dist: float = INF
	for i in num_of_particles:
		var pi = positions[i]
		var dirFrom = pi.direction_to(origin)
		var distance = pi.distance_to(origin)
		var error = 0.3 / distance
		if (dirFrom - dir).length() < error and distance < closest_dist:
			closest_idx = i
			closest_dist = distance
	return closest_idx

func _handle_select_at_ray(origin: Vector3, dir: Vector3):
	var idx = _find_closest_particle_to_ray(origin, dir)
	if idx != -1:
		selectedParticleIDX = idx
		selection_changed.emit(idx)
	else:
		selectedParticleIDX = -1
		selection_changed.emit(-1)

func _compute_interact_target_or_null(origin: Vector3, dir: Vector3):
	var idx = _find_closest_particle_to_ray(origin, dir)
	if idx == -1:
		return null
	return origin + (-dir) * positions[idx].distance_to(origin)


# ====== Public API ========
func queue_interaction(interaction: Dictionary):
	if interaction.type == InteractionType.ATTRACT_REPULSE_UPDATE:
		for i in interaction_queue.size():
			if interaction_queue[i].type == InteractionType.ATTRACT_REPULSE_UPDATE:
				interaction_queue[i] = interaction
				return
	interaction_queue.append(interaction)

func pause():
	play_state = PlayState.PAUSED

func resume():
	play_state = PlayState.PLAYING

func toggle_pause():
	if play_state == PlayState.PLAYING:
		pause()
	else:
		resume()

func step(count: int = 1):
	queued_step_count += count

func print_particle_debug(i: int):
	print("Particle %d: pos=%s vel=%s density=%.3f speed=%.3f" % [
		i, positions[i], velocities[i], densities[i], velocities[i].length()
	])

#===== Visualization ======
func visuallizeInteract(target_position:Vector3, mode:bool, aoe_radius:float):
	var small_sphere_instance
	if small_sphere_instance:
		small_sphere_instance.queue_free()
	var immediate_mesh_spheres = ImmediateMesh.new()
	immediate_mesh_spheres.clear_surfaces()
	
	var color
	if mode:
		color=Color(1,0,0,1)
	else:
		color=Color(0,1,1,1)
	
	immediate_mesh_spheres.surface_begin(Mesh.PRIMITIVE_LINES)
	immediate_mesh_spheres.surface_set_color(color)
	var num_segments = 16
	var num_rings = 8
	for i in range(num_segments):
		var angle1 = (i / float(num_segments)) * TAU
		var angle2 = ((i + 1) / float(num_segments)) * TAU
#		print(angle1," : ",angle2)
		for j in range(num_rings):
			var ring_angle1 = (j / float(num_rings)) * PI
			var ring_angle2 = ((j + 1) / float(num_rings)) * PI
		
			# XZ Plane (horizontal rings)
			var point1_xz = Vector3(sin(angle1) * sin(ring_angle1) * aoe_radius, cos(ring_angle1) * aoe_radius, cos(angle1) * sin(ring_angle1) * aoe_radius)
			var point2_xz = Vector3(sin(angle2) * sin(ring_angle1) * aoe_radius, cos(ring_angle1) * aoe_radius, cos(angle2) * sin(ring_angle1) * aoe_radius)
			
			immediate_mesh_spheres.surface_add_vertex(target_position + point1_xz)
			immediate_mesh_spheres.surface_add_vertex(target_position + point2_xz)

			# XY Plane (vertical rings)
			var point1_xy = Vector3(sin(angle1) * sin(ring_angle2) * aoe_radius, cos(ring_angle2) * aoe_radius, 0)
			var point2_xy = Vector3(sin(angle2) * sin(ring_angle2) * aoe_radius, cos(ring_angle2) * aoe_radius, 0)

			immediate_mesh_spheres.surface_add_vertex(target_position + point1_xy)
			immediate_mesh_spheres.surface_add_vertex(target_position + point2_xy)

			# YZ Plane (vertical rings)
			var point1_yz = Vector3(0, sin(angle1) * sin(ring_angle1) * aoe_radius, cos(angle1) * sin(ring_angle1) * aoe_radius)
			var point2_yz = Vector3(0, sin(angle2) * sin(ring_angle1) * aoe_radius, cos(angle2) * sin(ring_angle1) * aoe_radius)

			immediate_mesh_spheres.surface_add_vertex(target_position + point1_yz)
			immediate_mesh_spheres.surface_add_vertex(target_position + point2_yz)

	immediate_mesh_spheres.surface_end()
	
	immediate_mesh_spheres.surface_begin(Mesh.PRIMITIVE_LINES)
	immediate_mesh_spheres.surface_set_color(Color.BLACK)
	var num_rings2=num_rings/2
	for i in range(num_segments):
		var angle1 = (i / float(num_segments)) * TAU
		var angle2 = ((i + 1) / float(num_segments)) * TAU
#		print(angle1," : ",angle2)
		for j in range(num_rings2):
			var ring_angle1 = (j / float(num_rings2)) * PI
			var ring_angle2 = ((j + 1) / float(num_rings2)) * PI
		
			# XZ Plane (horizontal rings)
			var point1_xz = Vector3(sin(angle1) * sin(ring_angle1) * aoe_radius, cos(ring_angle1) * aoe_radius, cos(angle1) * sin(ring_angle1) * aoe_radius)
			var point2_xz = Vector3(sin(angle2) * sin(ring_angle1) * aoe_radius, cos(ring_angle1) * aoe_radius, cos(angle2) * sin(ring_angle1) * aoe_radius)
			
			immediate_mesh_spheres.surface_add_vertex(target_position + point1_xz*0.1)
			immediate_mesh_spheres.surface_add_vertex(target_position + point2_xz*0.1)

			# XY Plane (vertical rings)
			var point1_xy = Vector3(sin(angle1) * sin(ring_angle2) * aoe_radius, cos(ring_angle2) * aoe_radius, 0)
			var point2_xy = Vector3(sin(angle2) * sin(ring_angle2) * aoe_radius, cos(ring_angle2) * aoe_radius, 0)
			
			immediate_mesh_spheres.surface_add_vertex(target_position + point1_xy*0.1)
			immediate_mesh_spheres.surface_add_vertex(target_position + point2_xy*0.1)

			# YZ Plane (vertical rings)
			var point1_yz = Vector3(0, sin(angle1) * sin(ring_angle1) * aoe_radius, cos(angle1) * sin(ring_angle1) * aoe_radius)
			var point2_yz = Vector3(0, sin(angle2) * sin(ring_angle1) * aoe_radius, cos(angle2) * sin(ring_angle1) * aoe_radius)
			
			immediate_mesh_spheres.surface_add_vertex(target_position + point1_yz*0.1)
			immediate_mesh_spheres.surface_add_vertex(target_position + point2_yz*0.1)
	immediate_mesh_spheres.surface_end()
#	print("surface end")
	if immediate_mesh_spheres.get_surface_count() > 1:
		# Apply material to the first surface
		var material0 = StandardMaterial3D.new()
		material0.albedo_color = color
		immediate_mesh_spheres.surface_set_material(0, material0)
		var material1 = StandardMaterial3D.new()
		material1.albedo_color = color
		material1.albedo_color = Color.YELLOW
		immediate_mesh_spheres.surface_set_material(1,material1)
		
	# Assign it to a MeshInstance3D
	mesh_instance_spheres.mesh = immediate_mesh_spheres

func clear_visualization():
	if mesh_instance_spheres and mesh_instance_spheres.mesh:
		mesh_instance_spheres.mesh.clear_surfaces()

#========= debug functions =====
func _draw_velocity_arrows():
	var arrow_length_multiplier = 0.1  # Scale velocities for visibility
	var arrow_color = Color.RED       # Arrow color
	var immediate_mesh = ImmediateMesh.new()
	
	immediate_mesh.clear_surfaces()  # Clear previous frame
	immediate_mesh.surface_begin(Mesh.PRIMITIVE_LINES)
	
	for cur_particle in allParticles:
		var start = cur_particle.global_position
		var end = start + cur_particle.velocity * arrow_length_multiplier
		
		immediate_mesh.surface_add_vertex(start)
		immediate_mesh.surface_set_color(arrow_color)
		immediate_mesh.surface_add_vertex(end)
		immediate_mesh.surface_set_color(arrow_color)
	immediate_mesh.surface_end()
	if immediate_mesh.get_surface_count() > 0:
		# Apply material to the first surface
		var material = StandardMaterial3D.new()
		material.albedo_color = Color.RED
		immediate_mesh.surface_set_material(0, material)
	mesh_instance_arrows.mesh=immediate_mesh
	
func drawVector(vector:Vector3, Position:Vector3, Scale:int):

	var arrow_length_multiplier = Scale  # Scale velocities for visibility
	var arrow_color = Color.BLUE       # Arrow color
	var immediate_mesh = ImmediateMesh.new()
	
	immediate_mesh.clear_surfaces()  # Clear previous frame
	immediate_mesh.surface_begin(Mesh.PRIMITIVE_LINES)
	
	
	var start = Position
	var end = start + vector * arrow_length_multiplier
	
	immediate_mesh.surface_add_vertex(start)
	immediate_mesh.surface_set_color(arrow_color)
	immediate_mesh.surface_add_vertex(end)
	immediate_mesh.surface_set_color(arrow_color)
	immediate_mesh.surface_end()
	if immediate_mesh.get_surface_count() > 0:
		# Apply material to the first surface
		var material = StandardMaterial3D.new()
		material.albedo_color = Color.BLUE
		immediate_mesh.surface_set_material(0, material)
	mesh_instance_debug_arrow.mesh=immediate_mesh

func highlight_first_populated_grid():
	if populatedGrid==null:
		for gridID in range(hashParticles.size()):
			if hashParticles[gridID].size()>3:
				for particleID in hashParticles[gridID]:
					allParticles[particleID].affect()
				populatedGrid=gridID
				return
	else:
		for particleID in hashParticles[populatedGrid]:
			allParticles[particleID].affect()
	if populatedGrid==null:
		for gridID in range(hashParticles.size()):
			if hashParticles[gridID].size()>3		:
				for particleID in hashParticles[gridID]:
					allParticles[particleID].deselect()
				populatedGrid=gridID
				return
	else:
		for particleID in hashParticles[populatedGrid]:
			allParticles[particleID].deselect()	
	
