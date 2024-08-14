extends Node3D
class_name fluid

var Particles:Array[particle] = []

var numParticles=10
@export var target_density = 1
@export var target_viscosity = 1

var fluidType= preload("res://materials/water.tres")
var materialType = preload("res://materials/PhysicsWater.tres")
	
# Called when the node enters the scene tree for the first time.
func _ready():
	var currentParticle=particle.create(0,0,-1, 0.01, fluidType, materialType)
	Particles.append(currentParticle)
	add_child(Particles[0])
	#print(Particles[0].velocity)
	print(Particles[0].global_position)
	print()
	pass 


# Called every frame. 'delta' is the elapsed time since the previous frame.
func _process(delta):
	#Particles[0]._process(delta)
	#print(Particles[0].global_position)
	pass

