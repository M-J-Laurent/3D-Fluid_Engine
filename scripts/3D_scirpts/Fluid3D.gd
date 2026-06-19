@tool
extends Node3D
class_name Fluid3D

enum SubstepMode { PERFORMANCE, QUALITY }

@export var tool:bool = false
@export var debug:bool = false
@export var substep_mode: SubstepMode = SubstepMode.PERFORMANCE
@export var min_fps: float = 30.0           # QUALITY mode: target FPS floor
@export var velocity_limit: float = 10.0    # CFL: max particle speed
@export var cfl_safety: float = 0.4         # 0-1, lower = more stable
@export var max_substeps: int = 32          # hard ceiling — prevents death spirals
@export var min_delta_fps: float = 15.0     # absolute floor; below this we slow-mo
@export var quality_budget_fraction: float = 0.8  # leave headroom for rendering

var avg_step_time_sec: float = 0.001 # measured cost of a single sim step, EWMA-smoothed

var hashParticles=[]
var allParticles:Array[Particle3D]=[]
var num_of_particles:int=0

var selectedParticleIDX:int=-1
var interactData=[false,true,0,Vector3(0,0,0),10,1.5]

var rng := RandomNumberGenerator.new()

var dampMultiplier:float = 0.9
var target_density:float = 1.5
var pressureMultiplier:float = 15
var viscocityStrength:float = 0.01
var target_viscosity:float = 1
var smoothing_rad_mult:float = 4
var density_EWMA:float = 0
var alpha_EWMA:float = 0.7
var beta_EWMA:float = 1-alpha_EWMA

var gravConstant:float = 9.81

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


@export var order_of_inacuracy= 27
var inacuracy_multiplier = max(pow(10,(25-18)), pow(10,min(order_of_inacuracy-18,18)))

@warning_ignore("narrowing_conversion")
var inacurate_molecules_per_CubicMeter:int = pow(inacuracy_multiplier,-1) * molecules_per_CubicMeter_accuratepart
var inacurate_CubicMeter_per_molecule = pow(inacuracy_multiplier, 1) * CubicMeter_per_molecule_accuratepart

var inacurate_space_between_molecules= inacuracy_multiplier * space_between_molecules
var inacurate_radius:float = snapped(pow((inacurate_CubicMeter_per_molecule * (3.0/(4.0*PI))), 1.0/3.0), 0.0001)


var smoothing_radius:float = inacurate_radius * smoothing_rad_mult

var boundary_dim=Vector3(4.6,1.8,4.6)
var boundary_pos=Vector3(Vector3(0,0.1,0))
	
var fluidType:= preload("res://materials/water.tres")
var materialType := preload("res://materials/PhysicsWater.tres")
	
var mesh_instance_arrows
var mesh_instance_spheres
var mesh_instance_debug_arrow

var populatedGrid=null

var EffectiveGridPositions
	
	
	
func HashPosition(Position:Vector3):
	var mod;
	var CellX:int=abs(int(Position.x/smoothing_radius))
	var CellY:int=abs(int(Position.y/smoothing_radius))
	var CellZ:int=abs(int(Position.z/smoothing_radius))
	if Position.x<0 and Position.y<0 and Position.z<0:
		mod=7
	elif Position.x<0 and Position.y<0:
		mod=6						
	elif Position.x<0 and Position.z<0:
		mod=5
	elif Position.y<0 and Position.z<0:
		mod=4
	elif Position.x<0:
		mod=3
	elif Position.y<0:
		mod=2
	elif Position.z<0:
		mod=1
	else:
		mod=0
	var HashValue=(((CellX*9737333)+(CellY*32479)+(CellZ*481899))%(8*num_of_particles))+mod
	return HashValue
	
func reHash():																												
	for bucket in hashParticles:
		bucket.clear()
	for _particle in allParticles:
		var currentHash=HashPosition(_particle.global_position)
		hashParticles[currentHash].append(_particle.id)


# Called when the node enters the scene tree for the first time.
func _ready():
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

func _generate_water(l,w,h, _position):
	var volume:int = (l * w * h)/6
	num_of_particles= volume * inacurate_molecules_per_CubicMeter
	print(num_of_particles)
	
	#size to maximum hash value
	hashParticles.resize(8 * num_of_particles + 8)
	for i in hashParticles.size():
		hashParticles[i] = []
	
	
#	num_of_particles = 100
	var Fowner = get_tree().edited_scene_root
	var edge = Vector3(_position.x+(l*0.5), _position.y+(h*0.5), _position.z+(w*0.5))
	for i in range(num_of_particles):
		var currentPosition=Vector3(edge.x-rng.randf_range(inacurate_radius,l-(inacurate_radius)),
									edge.y - rng.randf_range(inacurate_radius,h-(inacurate_radius)), 
									edge.z-rng.randf_range(inacurate_radius,w-(inacurate_radius)))
#		print(currentPosition)
		var currentHash=HashPosition(currentPosition)
		var cur_particle=Particle3D.create(currentPosition, inacurate_radius, fluidType, boundary_dim, boundary_pos, dampMultiplier, Fowner, i)
		allParticles.append(cur_particle)
		hashParticles[currentHash].append(i)
		allParticles[i].owner = Fowner
		add_child(cur_particle)
		
		

func handle_bounds(particle_idx, l, w, h, _position):
	var particle = allParticles[particle_idx]
	var relative_pos = particle.global_position - _position
	var limits = Vector3(l * 0.5, h * 0.5, w * 0.5) - Vector3.ONE * inacurate_radius
	for axis in 3:
		if relative_pos[axis] > limits[axis]:
			var penetration = relative_pos[axis] - limits[axis]
			particle.global_position[axis] = _position[axis] + limits[axis] - penetration
			particle.velocity[axis] *= -dampMultiplier
		elif relative_pos[axis] < -limits[axis]:
			var penetration = -limits[axis] - relative_pos[axis]
			particle.global_position[axis] = _position[axis] - limits[axis] + penetration
			particle.velocity[axis] *= -dampMultiplier
	

func _get_neighbor_ids(particle: Particle3D):
	var neighbors = []
	for offset in EffectiveGridPositions:
		var h = HashPosition(offset + particle.global_position)
		if h < hashParticles.size():
			for pid in hashParticles[h]:
				if pid != particle.id and not neighbors.has(pid):
					neighbors.append(pid)
	return neighbors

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
	

func Calculate_Density(currentParticle:Particle3D):
	var density:float = 0
	const mass:float = 1
	var hash:int
	var neighborPos
	var distance:float
	for grid in EffectiveGridPositions:
		grid+=currentParticle.global_position
		hash= HashPosition(grid)
		for neighborID in hashParticles[hash]:
			if neighborID==currentParticle.id: continue
			neighborPos=allParticles[neighborID].global_position
			distance = abs(currentParticle.global_position.distance_to(neighborPos))
			if distance >= smoothing_radius: continue
			var influence:float = _smoothing_function2(smoothing_radius, distance)
			density+= mass*influence
	return density


func _Desnity_to_Pressure(density:float):
	var Density_error= (density-target_density)/target_density
	var pressure = Density_error * pressureMultiplier
	return pressure

func _Shared_Pressure(DensityA:float, DensityB:float):
	var pressureA= _Desnity_to_Pressure(DensityA)
	var pressureB= _Desnity_to_Pressure(DensityB)
	return (pressureA+pressureB)/2

func Calculate_Pressure(currentParticle:Particle3D):
	var limit = 1
	var PressureForce:Vector3 = Vector3.ZERO
	const mass:float = 1
	var hash:int
	var neighbor
	var distance:float
	for grid in EffectiveGridPositions:
		grid+=currentParticle.global_position
		hash= HashPosition(grid)
		for neighborID in hashParticles[hash]:
			if neighborID==currentParticle.id: continue
			neighbor=allParticles[neighborID]
			distance = abs(currentParticle.global_position.distance_to(neighbor.global_position))
			if distance >= smoothing_radius: continue
			var direction = Vector3.ZERO
			if distance>0:
				direction = currentParticle.global_position.direction_to(neighbor.global_position)
			else:
				while direction == Vector3.ZERO:
					direction = Vector3(randf() - 0.5, randf() - 0.5, randf() - 0.5).normalized()
			var slope:float = _smoothing_function_derivative2(smoothing_radius, distance)
			var density= max(neighbor.density, 0.0001)
			var sharedPressure= _Shared_Pressure(density, currentParticle.density)
			var CurrentPressure= sharedPressure * direction * slope * mass / density
			PressureForce+= CurrentPressure
	return PressureForce

func viscosity_smoothing_function(distance, smoothing_radius):
	return 12/(PI*pow(smoothing_radius,4))
	

func Calculate_Viscosity_Force(currentParticle:Particle3D):
	var viscosityForce:Vector3 = Vector3.ZERO
	var hash:int
	var neighbor
	var dst:float
	for grid in EffectiveGridPositions:
		grid+=currentParticle.global_position
		hash= HashPosition(grid)
		for neighborID in hashParticles[hash]:
			if neighborID==currentParticle.id: continue
			neighbor=allParticles[neighborID]
			dst = currentParticle.global_position.distance_to(neighbor.global_position)
			if dst>smoothing_radius: continue
			var influence = viscosity_smoothing_function(dst, smoothing_radius)
			viscosityForce += (neighbor.velocity-currentParticle.velocity)*influence
	return viscosityForce * viscocityStrength
				
				
var avDens = 0

func _process(delta):
	if not (tool or not Engine.is_editor_hint()): return
	if len(hashParticles) == 0: return

	#find subsets needed for stability needs
	delta = min(delta, 1.0 / min_delta_fps)
	var stability_dt = cfl_safety * smoothing_radius / max(velocity_limit, 0.001)
	var substeps_for_stability: int = int(ceil(delta / stability_dt))
	var substeps: int
	match substep_mode:
		SubstepMode.PERFORMANCE:
			substeps = substeps_for_stability
		SubstepMode.QUALITY:
			var frame_budget = quality_budget_fraction / min_fps
			var substeps_for_fps: int = int(floor(frame_budget / max(avg_step_time_sec, 0.0001)))
			# stability wins — if min_fps demands fewer substeps than stability
			# requires, we go slower than min_fps rather than explode
			substeps = max(substeps_for_stability, substeps_for_fps)
	# run physics calculations
	substeps = clamp(substeps, 1, max_substeps)
	var sub_delta = delta / substeps
	for i in substeps:
		var t0 = Time.get_ticks_usec()
		_simulation_step(sub_delta)
		var elapsed = (Time.get_ticks_usec() - t0) / 1_000_000.0
		avg_step_time_sec = 0.1 * elapsed + 0.9 * avg_step_time_sec
	
	#visual info
	unhighlight_all()
	if debug:
		_draw_velocity_arrows()
		highlight_first_populated_grid()
	if selectedParticleIDX != -1:
		var sel_hash = HashPosition(allParticles[selectedParticleIDX].global_position)
		for affectedParticleID in hashParticles[sel_hash]:
			if affectedParticleID != selectedParticleIDX:
				allParticles[affectedParticleID].affect()


func _simulation_step(delta):
	reHash()
	avDens = 0
	for _particle in allParticles:
		var dens = Calculate_Density(_particle)
		avDens += dens
		_particle.density = dens
	avDens /= allParticles.size()
	density_EWMA = beta_EWMA * avDens + alpha_EWMA * density_EWMA

	for _particle in allParticles:
		var pressureForce = Calculate_Pressure(_particle)
		if _particle.density > 0:
			_particle.velocity += pressureForce / _particle.density * delta

	for _particle in allParticles:
		var viscosityForce = Calculate_Viscosity_Force(_particle)
		if _particle.density > 0:
			_particle.velocity += viscosityForce / _particle.density * delta

	# Velocity clamp
	for _particle in allParticles:
		if _particle.velocity != Vector3.ZERO:
			if sign(_particle.velocity.x) == 1: _particle.velocity.x = min(_particle.velocity.x, velocity_limit)
			else: _particle.velocity.x = max(_particle.velocity.x, -velocity_limit)
			if sign(_particle.velocity.y) == 1: _particle.velocity.y = min(_particle.velocity.y, velocity_limit)
			else: _particle.velocity.y = max(_particle.velocity.y, -velocity_limit)
			if sign(_particle.velocity.z) == 1: _particle.velocity.z = min(_particle.velocity.z, velocity_limit)
			else: _particle.velocity.z = max(_particle.velocity.z, -velocity_limit)
	attract_repulse_particles()
	
	for _particleID in range(allParticles.size()):
		handle_bounds(_particleID, boundary_dim.x, boundary_dim.z, boundary_dim.y, boundary_pos)
		allParticles[_particleID].velocity += Vector3.DOWN * gravConstant * delta
		allParticles[_particleID].global_position += allParticles[_particleID].velocity * delta


func attract_repulse_particles():
	if interactData[0]==true:
		for i in range(allParticles.size()):
			if allParticles[i].global_position.distance_to(interactData[3]) <= smoothing_radius*interactData[5]:
				if interactData[1]==true:
					allParticles[i].velocity+=interactData[4]*allParticles[i].global_position.direction_to(interactData[3])
				else:
					allParticles[i].velocity+=-1*interactData[4]*allParticles[i].global_position.direction_to(interactData[3])
		visuallizeInteract(interactData[3], interactData[1], smoothing_radius*interactData[5])

	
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

func Find_And_Select_Particle(viewerPosition:Vector3, dirTo:Vector3):
	var closest_particleIDX=null
	for i in len(allParticles):
		var dirFrom=allParticles[i].global_position.direction_to(viewerPosition)
		var distance=allParticles[i].global_position.distance_to(viewerPosition)
		var error = 0.3/distance
		if closest_particleIDX:
			if ((dirFrom)-dirTo).length() < error and distance < allParticles[closest_particleIDX].global_position.distance_to(viewerPosition):
				closest_particleIDX=i
		else:
			if ((dirFrom)-dirTo).length()<error:
				closest_particleIDX=i
#deselect old particles
	if selectedParticleIDX!=-1:
		allParticles[selectedParticleIDX].deselect()
		for neighborID in _get_neighbor_ids(allParticles[selectedParticleIDX]):
			var neighbor=allParticles[neighborID]
			neighbor.deselect()
#select new
	if closest_particleIDX:
		allParticles[closest_particleIDX].select()
		for neighborID in _get_neighbor_ids(allParticles[closest_particleIDX]):
			var neighbor=allParticles[neighborID]
			neighbor.affect()
		selectedParticleIDX=closest_particleIDX
		return allParticles[closest_particleIDX]
	else:
		selectedParticleIDX=-1
	return null

func Find_and_Interact_Point(mode,  viewerPosition:Vector3, dirTo:Vector3,):
	var closest_particleIDX=null
	for i in len(allParticles):
		var dirFrom=allParticles[i].global_position.direction_to(viewerPosition)
		var distance=allParticles[i].global_position.distance_to(viewerPosition)
		var error = 0.3/distance
		if closest_particleIDX:
			if ((dirFrom)-dirTo).length() < error and distance < allParticles[closest_particleIDX].global_position.distance_to(viewerPosition):
				closest_particleIDX=i
		else:
			if ((dirFrom)-dirTo).length()<error:
				closest_particleIDX=i
	if closest_particleIDX:
		var distanceToInteract = allParticles[closest_particleIDX].global_position.distance_to(viewerPosition)
		Start_Attract_Repulse(mode, -dirTo, distanceToInteract, viewerPosition)

	
func Start_Attract_Repulse(mode:bool, lookDir:Vector3, distanceTo:float, lookingFrom:Vector3):
	interactData[0]=true
	interactData[1]=mode
	interactData[2]=distanceTo
	interactData[3]=lookDir*distanceTo+lookingFrom
	attract_repulse_particles()
	pass # Replace with function body.

func Stop_Attract_Repulse():
	interactData[0]=false
	clear_visualization()
	pass # Replace with function body.


func Update_Attract_Repulse(lookingAt:Vector3, lookingFrom:Vector3):
	interactData[3]=lookingAt*interactData[2]+lookingFrom
	pass # Replace with function body.

	
#debug functions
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


func unhighlight_all():
	for particle in allParticles:
		particle.deselect()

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
	
