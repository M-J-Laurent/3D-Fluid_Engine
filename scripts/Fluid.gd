extends Node3D
class_name fluid

var Particles:Array[particle] = []

var numParticles=10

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


@export var order_of_inacuracy= 27
var inacuracy_multiplier = max(pow(10,(25-18)), pow(10,min(order_of_inacuracy-18,18)))

var innacurate_molecules_per_meter:int = pow(inacuracy_multiplier,-1) * molecules_per_CubicMeter_accuratepart
var innacurate_CubicMeter_per_molecule = inacuracy_multiplier * CubicMeter_per_molecule_accuratepart



@export var target_density = 1
@export var target_viscosity = 1

var fluidType= preload("res://materials/water.tres")
var materialType = preload("res://materials/PhysicsWater.tres")
	
# Called when the node enters the scene tree for the first time.
func _ready():
	print(molecules_per_CubicMeter_accuratepart)
	print(CubicMeter_per_molecule_accuratepart)
	
	print(inacuracy_multiplier)
	
	print(innacurate_molecules_per_meter)
	print(innacurate_CubicMeter_per_molecule)
	for i in range(5):
		var currentParticle=particle.create(0+i*(0.2),0,-1.5, 0.1, fluidType, materialType)
		Particles.append(currentParticle)
		add_child(Particles[i])
	#print(Particles[0].velocity)
	
	print()
	pass 


# Called every frame. 'delta' is the elapsed time since the previous frame.
func _process(delta):
	#Particles[0]._process(delta)
#	print(Particles[0].global_position)
	pass

