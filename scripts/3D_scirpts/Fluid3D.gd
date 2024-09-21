@tool
extends Node3D
class_name Fluid3D

@export var tool:bool = false
var Particles:Array[Particle3D] = []
var Densities:Array[float]=[]
signal update_density

var rng = RandomNumberGenerator.new()

@export var dampMultiplier:float = 0.95
@export var target_density:float = 0.2
@export var pressureMultiplier:float =10
@export var target_viscosity:float = 1
@export var smoothing_rad_mult:float = 3.5
var averagedDensity = 0
var num_avgs=0

var gravConstant := 9.8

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
var inacurate_radius = snapped(pow((inacurate_CubicMeter_per_molecule * (3.0/(4.0*PI))), 1.0/3.0), 0.0001)


var smoothing_radius = inacurate_radius * smoothing_rad_mult

var boundary_dim=Vector3(4.6,4.6,1.8)
var boundary_pos=Vector3(Vector3(0,0.1,0))
	
var fluidType= preload("res://materials/water.tres")
var materialType = preload("res://materials/PhysicsWater.tres")


	
# Called when the node enters the scene tree for the first time.
func _ready():
	print(molecules_per_CubicMeter_accuratepart)
	print(CubicMeter_per_molecule_accuratepart)
	
	print(inacuracy_multiplier, order_of_inacuracy)
	
	print(inacurate_molecules_per_CubicMeter)
	print(inacurate_CubicMeter_per_molecule)
	print(pow(inacurate_CubicMeter_per_molecule,-1))
	print(inacurate_radius)
	print(smoothing_radius)
#	for i in range(5):
#		var currentParticle=particle.create(0+i*(0.2), 0, -1.5, inacurate_radius, fluidType, materialType)
#		Particles.append(currentParticle)
#		add_child(Particles[i])
	#print(Particles[0].velocity)
	
	print()
	print((1.8-inacurate_radius)/2)
	_generate_water(boundary_dim.x, boundary_dim.y, boundary_dim.z, boundary_pos)
	pass 

func _generate_water(l,w,h, _position):
	var volume:int = l * w * h/4
	var num_of_particles:int= volume * inacurate_molecules_per_CubicMeter
	print(num_of_particles*4)
#	num_of_particles = 200
	var edge = Vector3(_position.x + (l * 0.5) - inacurate_radius, _position.y + (h * 0.5) - inacurate_radius, _position.z + (w * 0.5) - inacurate_radius)
#	for i in range(num_of_particles):
#		Particles.append(particle.create(edge.x - ((i % num_of_particles) * inacurate_space_between_molecules),edge.y, edge.z - ((i % num_of_particles) * inacurate_space_between_molecules), inacurate_radius, fluidType, materialType))
#		add_child(Particles[i])
#	print(get_tree())
	for i in range(num_of_particles):
#		await get_tree().create_timer(0.01).timeout
		var Fowner = get_tree().edited_scene_root
#		print(get_tree().edited_scene_root)
#		var curparticle=Particle3D.new()
#		curparticle.owner = get_tree().edited_scene_root
#		Particles.append(curparticle.create(edge.x - rng.randf_range(0,l-(2*inacurate_radius)), edge.y - rng.randf_range(0,h-(2*inacurate_radius)), edge.z - rng.randf_range(0,w-(2*inacurate_radius)), inacurate_radius, fluidType, boundary_dim, boundary_pos, dampMultiplier, Fowner))
		Particles.append(Particle3D.create1(edge.x - rng.randf_range(0,l-(2*inacurate_radius)), edge.y - rng.randf_range(0,h-(2*inacurate_radius)), edge.z - rng.randf_range(0,w-(2*inacurate_radius)), inacurate_radius, fluidType, boundary_dim, boundary_pos, dampMultiplier, Fowner))
		Particles[i].owner = Fowner
#		print(Fowner, " ", get_tree().edited_scene_root)
		add_child(Particles[i])
#		Particles[i].owner = get_tree().edited_scene_root
		
		
		
# Called every frame. 'delta' is the elapsed time since the previous frame.

func _handle_bounds(particle_idx, l, w, h, _position):
	var relative_Pposition = Particles[particle_idx].global_position - _position
	if abs(relative_Pposition.x) >= (l)/2 -inacurate_radius:
		Particles[particle_idx].velocity.x *= -1 * dampMultiplier
	if relative_Pposition.y <= -(h)/2 +inacurate_radius:
		if relative_Pposition.y> (h)/2:
			print(Particles[particle_idx].velocity.y)
		Particles[particle_idx].velocity.y *= -1 * dampMultiplier
	if abs(relative_Pposition.z) >= (w)/2 -inacurate_radius:
		Particles[particle_idx].velocity.z *= -1 * dampMultiplier

#func _handle_bounds(Particle, l, w, h, _position):
#	var relative_Pposition = abs(Particle.global_position - _position)
#	if relative_Pposition.x >= (l)/2 -inacurate_radius:
#		Particle.velocity.x *= -1 * dampMultiplier
#	if relative_Pposition.y >= (h)/2 -inacurate_radius:
##		print("hi")
#		Particle.velocity.y *= -1 * dampMultiplier
#	if relative_Pposition.z >= (w)/2 -inacurate_radius:
#		Particle.velocity.z *= -1 * dampMultiplier
#	return Particle
func _smoothing_function(radius, distance):
	distance/=radius
	radius=1
	var volume = (PI*pow(radius,5))/10.0
	var value = max(0,radius-distance)
	return pow(value,3)/volume

func _smoothing_function2(distance):
	var volume = (PI*pow(1,5))/10.0
	var value = max(0,1-distance)
	return pow(value,3)/volume

func _smoothing_function_derivative(radius,distance):
	if distance >=radius: return 0
	distance/=radius
	radius=1
	var difference = max(0,radius - distance)
	var scalar = -30/ (PI * pow(radius,5))
	return scalar * pow(difference,2)
	
func _smoothing_function_derivative2(distance):
	if distance >=1: return 0
	var difference = max(0,1 - distance)
	var scalar = -15/ (PI * pow(1,5))
	return scalar * pow(difference,2)
	
func _Calculate_Density(CurrentParticle:int):
	var density:float = 0
	const mass:float = 1
	for _particle in range(len(Particles)):
		if _particle!=CurrentParticle:
			var distance:float = abs(Particles[CurrentParticle].global_position.distance_to(Particles[_particle].global_position))
			var influence:float = _smoothing_function(smoothing_radius, distance)
			if influence>10:
				print(distance)
				print(influence)
				print()
			density+= mass*influence
	return density

func _Desnity_to_Pressure(density:float):
	var Density_error= density-target_density
	var pressure = Density_error * pressureMultiplier
	return pressure

func _Shared_Pressure(DensityA:float, DensityB:float):
	var pressureA= _Desnity_to_Pressure(DensityA)
	var pressureB= _Desnity_to_Pressure(DensityB)
	return (pressureA+pressureB)/2

func _Calculate_Property_Gradient(CurrentParticle:int):
	var gradientProperty:Vector3 = Vector3.ZERO
	const mass:float = 1
	for _particle in range(len(Particles)):
		if _particle!=CurrentParticle:
			var distance:float = abs(Particles[CurrentParticle].global_position.distance_to(Particles[_particle].global_position))
			var direction = Vector3.ZERO
			if distance>0:
				direction = (Particles[CurrentParticle].global_position-Particles[_particle].global_position)/distance
			else:
				direction= Vector3(rng.randi_range(-1,1), rng.randi_range(-1,1), rng.randi_range(-1,1))
			var slope:float = _smoothing_function_derivative(smoothing_radius, distance)
			var density= Densities[_particle]
			gradientProperty+= density * direction * slope * mass / density
	return gradientProperty
	
func _Calculate_Pressure(CurrentParticle:int):
	var PressureForce:Vector3 = Vector3.ZERO
	const mass:float = 1
	for _particle in range(len(Particles)):
		if _particle!=CurrentParticle:
			var distance:float = abs(Particles[CurrentParticle].global_position.distance_to(Particles[_particle].global_position))
			if distance > smoothing_radius: continue
			var direction = Vector3.ZERO
			if distance>0:
				direction = (Particles[CurrentParticle].global_position-Particles[_particle].global_position)/distance
			else:
				direction= Vector3(rng.randi_range(-1,1), rng.randi_range(-1,1), rng.randi_range(-1,1))
				if direction.x ==0 and direction.y ==0 and direction.z==0:
					var axis=rng.randi_range(0,2)
					var Sign= rng.randi_range(1,2)
					var pos:float
					if Sign==1:
						pos=-1
					else:
						pos=1
					if axis==0:
						direction.x=pos
					elif axis==1:
						direction.y=pos
					else:
						direction.z=pos
			var slope:float = _smoothing_function_derivative(smoothing_radius, distance)
			var density= Densities[_particle]
			var sharedPressure= _Shared_Pressure(density, Densities[CurrentParticle])
			var test= _Desnity_to_Pressure(density) * direction * slope * mass / density
#			if test.x >20 or test.x<-20 or test.y >20 or test.y<-20 or test.z >20 or test.z<-20:
#				print(_Desnity_to_Pressure(density))
#				print(distance)
#				print(slope)
#				print(density)
#				print()
			PressureForce+= -sharedPressure * direction * slope * mass / density
#	print(PressureForce)
	return PressureForce


func _thread_bound_position(Particle, delta):
	var boundary_dim=Vector3(4.6,4.6,1.8)
	var boundary_pos=Vector3(Vector3(0,0.1,0))
	Particle=_handle_bounds(Particle, boundary_dim.x, boundary_dim.y, boundary_dim.z, boundary_pos)
	Particle.global_position+= Particle.velocity * delta
	Particle=_handle_bounds(Particle, boundary_dim.x, boundary_dim.y, boundary_dim.z, boundary_pos)
	return Particle
	

func _process(delta):
	if tool or not Engine.is_editor_hint():
		var Threads= []
		var avDens=0
		if len(Particles)>200:
			Densities=[]
			for i in range(len(Particles)):
				Particles[i].velocity+= Vector3.DOWN * gravConstant * delta
				var dens=_Calculate_Density(i)
				avDens+=dens
	#			print(dens)
				Densities.append(dens)
			avDens/=len(Particles)
#			print(avDens)
			if num_avgs==0:
				averagedDensity=avDens
				num_avgs+=1
			else:
				averagedDensity= ((averagedDensity*num_avgs)+avDens)/(num_avgs+1)
				num_avgs+=1
			emit_signal("update_density", averagedDensity)
			for i in range(len(Particles)):
				var pressureForce = _Calculate_Pressure(i)
				var pressure_acceleration=Vector3.ZERO
				if Densities[i]>0:
					pressure_acceleration = pressureForce/Densities[i]
					var vel=pressure_acceleration*delta
	#				print(vel)
				Particles[i].velocity+= pressure_acceleration * delta
	#			if Particles[i].velocity.x>25 or Particles[i].velocity.x<-25 or Particles[i].velocity.y>25 or Particles[i].velocity.y<-25 or Particles[i].velocity.z>25 or Particles[i].velocity.z<-25:
	#				print(Particles[i].velocity)
	#		for i in range(len(Particles)):
	#			Threads.append(Thread.new())
	#			Particles[i]=Threads[i].start(_thread_bound_position.bind(Particles[i], delta))
	#			Threads[i].wait_to_finish()
			for i in range(len(Particles)):
				if Particles[i].velocity!=Vector3.ZERO:
					if Particles[i].velocity.x/abs(Particles[i].velocity.x) ==1:
						Particles[i].velocity.x=min(Particles[i].velocity.x,0.5)
					else:
						Particles[i].velocity.x=max(Particles[i].velocity.x,-0.5)

					if Particles[i].velocity.y/abs(Particles[i].velocity.y) ==1:
						Particles[i].velocity.y=min(Particles[i].velocity.y,0.5)
					else:
						Particles[i].velocity.y=max(Particles[i].velocity.y,-0.5)

					if Particles[i].velocity.z/abs(Particles[i].velocity.z) ==1:
						Particles[i].velocity.z=min(Particles[i].velocity.z,0.5)
					else:
						Particles[i].velocity.z=max(Particles[i].velocity.z,-0.5)
	#			print(Densities[i])
	#			print(Particles[i].velocity)
	#			print()
				_handle_bounds(i, boundary_dim.x, boundary_dim.y, boundary_dim.z, boundary_pos)
				Particles[i].global_position+= Particles[i].velocity * delta
			print(averagedDensity)
			
	#			_handle_bounds(i, boundary_dim.x, boundary_dim.y, boundary_dim.z, boundary_pos)
		#	if len(Particles)>0:
		#		print(Particles[0].global_position)
		pass
