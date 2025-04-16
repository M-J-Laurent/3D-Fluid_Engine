@tool
extends Node2D
class_name Particle2D

var body = MeshInstance2D.new()
#var colision = CollisionShape3D.new()

var gravConstant := 9.8
var velocity := Vector2.ZERO
var radius:float
var select=false
#var boundary:Vector2
#var boundPosition:Vector2
#var dampMultiplier:float


func _ready():
	pass # Replace with function body.


func _process(delta):
#	velocity+= Vector3.DOWN * gravConstant * delta
#	_handle_bounds(boundary.x, boundary.y, boundary.z, boundPosition)
#	global_position+= velocity * delta
	
	pass
#
#func _handle_bounds(l, w, _position):
#	var relative_Pposition = abs(global_position - _position)
##	print()
#	if relative_Pposition.x >= (l)/2-radius and relative_Pposition.x <= ((l)/2-radius)+0.01:
#		velocity.x *= -1 * dampMultiplier
#	if relative_Pposition.y >= (w)/2-radius:
#		velocity.y *= -1 * dampMultiplier


static func create1(x:float,y:float, rad:float, fluidtype, bounds:Vector2, bound_position:Vector2, damp_multiplier:float, Fowner):
	var instance = Particle2D.new() 
	instance.owner= Fowner
	instance.position =  Vector2(x,y)
#	instance.boundary=bounds
#	instance.boundPosition=bound_position
#	instance.dampMultiplier=damp_multiplier
	instance.radius=rad
	
#	instance.add_child(instance.colision)
	
	
	var mesh= SphereMesh.new()
	mesh.radius=rad
	mesh.radial_segments=32
	mesh.height=rad*2
	mesh.material = fluidtype
#	var shape = SphereShape3D.new()
#	shape.radius=rad

	instance.body.mesh= mesh
	instance.add_child(instance.body)
	instance.body.owner = Fowner
#	instance.colision.shape = shape
	return instance
	
static func create(x:float,y:float, rad:float, fluidtype, Fowner):
	var instance = Particle2D.new() 
	instance.owner= Fowner
	instance.global_position =  Vector2(x,y)
	instance.radius=rad
	
#	instance.add_child(instance.colision)
	
	
	var mesh= SphereMesh.new()
	mesh.radius=rad
	mesh.radial_segments=32
	mesh.height=rad*2
	mesh.material = fluidtype
#	var shape = SphereShape3D.new()
#	shape.radius=rad

	instance.body.mesh= mesh
	instance.add_child(instance.body)
	instance.body.owner = Fowner
#	instance.colision.shape = shape
	return instance
