extends Node3D
class_name fluid

var Particles:Array[particle] = []

const Water_grams_per_mole= 18.02
const grams_per_liter_Water= 1000.0
const mole_per_liter_Water = grams_per_liter_Water/Water_grams_per_mole
const CubicMeter_per_liter_Water = 0.001
const mole_per_CubicMeter_Water = mole_per_liter_Water / CubicMeter_per_liter_Water
const Avagadros_Number_powers:int = pow(10,18)
const Avagadros_Number_accuratepart:int = 6.02*pow(10,5)
const molecules_per_CubicMeter_accuratepart= mole_per_CubicMeter_Water*Avagadros_Number_accuratepart

var CubicCentimeter_per_molecule_powers=pow(10,-18)
var CubicCentimeter_per_molecule_accuratepart= 2.989*pow(10,-5)
var CubicMeter_per_centimeter=pow(10,-6)
var CubicMeter_per_molecule_accuratepart= CubicMeter_per_centimeter * CubicCentimeter_per_molecule_accuratepart
var CubicMeter_per_molecule_powers= CubicMeter_per_centimeter * CubicCentimeter_per_molecule_powers

const space_between_molecules= 0.29*pow(10,-9)


@export var order_of_inacuracy= 27
var inacuracy_multiplier = max(pow(10,(25-18)), pow(10,min(order_of_inacuracy-18,18)))

var inacurate_molecules_per_CubicMeter:int = pow(inacuracy_multiplier,-1) * molecules_per_CubicMeter_accuratepart
var inacurate_CubicMeter_per_molecule = inacuracy_multiplier * CubicMeter_per_molecule_accuratepart

var inacurate_space_between_molecules= inacuracy_multiplier * space_between_molecules
var inacurate_radius = snapped(pow((inacurate_CubicMeter_per_molecule * (3.0/(4.0*PI))), 1.0/3.0), 0.0001)

@export var target_density = 1
@export var target_viscosity = 1

var fluidType= preload("res://materials/water.tres")
var materialType = preload("res://materials/PhysicsWater.tres")
	
# Called when the node enters the scene tree for the first time.
func _ready():
	print(molecules_per_CubicMeter_accuratepart)
	print(CubicMeter_per_molecule_accuratepart)
	
	print(inacuracy_multiplier, order_of_inacuracy)
	
	print(inacurate_molecules_per_CubicMeter)
	print(inacurate_CubicMeter_per_molecule)
	print(inacurate_radius)
	
#	for i in range(5):
#		var currentParticle=particle.create(0+i*(0.2), 0, -1.5, inacurate_radius, fluidType, materialType)
#		Particles.append(currentParticle)
#		add_child(Particles[i])
	#print(Particles[0].velocity)
	
	print()
	_generate_water(4.6,1.8,4.6, Vector3(0,0.1,0))
	
	pass 

func _generate_water(l,w,h, _position, ):
	var volume = l * w * h
	var num_of_particles:int= volume * inacurate_molecules_per_CubicMeter
	var edge = Vector3(_position.x + (l * 0.5), _position.y + (h * 0.5), _position.z + (w * 0.5))
#	for i in range(num_of_particles):
#		Particles.append(particle.create(edge.x - ((i % num_of_particles) * inacurate_space_between_molecules),edge.y, edge.z - ((i % num_of_particles) * inacurate_space_between_molecules), inacurate_radius, fluidType, materialType))
#		add_child(Particles[i])
	for i in range(num_of_particles):
		await get_tree().create_timer(0.1).timeout
		if i%2==0:
			Particles.append(particle.create(_position.x,_position.y+(w),_position.z, inacurate_radius, fluidType, materialType))
		else:
			Particles.append(particle.create(_position.x+0.05,_position.y+(w),_position.z, inacurate_radius, fluidType, materialType))
		add_child(Particles[i])
		
# Called every frame. 'delta' is the elapsed time since the previous frame.
func _process(delta):
	#Particles[0]._process(delta)
	#print(Particles[0].global_position)
	pass

