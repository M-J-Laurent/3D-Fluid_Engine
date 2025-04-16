@tool
extends Node3D
class_name Particle3D

var body = MeshInstance3D.new()
var CurSimMaterial=null
#var colision = CollisionShape3D.new()

var gravConstant := 9.8
var velocity := Vector3.ZERO
var radius:float
var boundary:Vector3
var boundPosition:Vector3
var dampMultiplier:float
var selected:bool=false
var density:float

func select():
#	print("hi")
	var newMaterial = StandardMaterial3D.new()
	newMaterial.albedo_color=Color(0.5,1,1,1)
	newMaterial.emission_enabled=true
	newMaterial.emission=Color(0,0,1,1)
	newMaterial.emission_energy_multiplier=16
	body.mesh.set_material(newMaterial)
	
func deselect():
	body.mesh.set_material(CurSimMaterial)

#
#func _handle_bounds(l, w, h, _position):
#	var relative_Pposition = abs(global_position - _position)
##	print()
#	if relative_Pposition.x >= (l)/2-radius and relative_Pposition.x <= ((l)/2-radius)+0.01:
#		velocity.x *= -1 * dampMultiplier
#	if relative_Pposition.y >= (h)/2-radius:
#		velocity.y *= -1 * dampMultiplier
#	if relative_Pposition.z >= (w)/2-radius:
#		velocity.z *= -1 * dampMultiplier


static func create1(x:float,y:float,z:float, rad:float, fluidtype, bounds:Vector3, bound_position:Vector3, damp_multiplier:float, Fowner):
	var instance = Particle3D.new() 
	instance.owner= Fowner
	instance.position =  Vector3(x,y,z)
	instance.boundary=bounds
	instance.boundPosition=bound_position
	instance.dampMultiplier=damp_multiplier
	instance.radius=rad
	
#	instance.add_child(instance.colision)
	
	
	var mesh= SphereMesh.new()
	mesh.radius=rad
	mesh.radial_segments=32
	mesh.height=rad*2
	mesh.material = fluidtype
	instance.CurSimMaterial=fluidtype
#	var shape = SphereShape3D.new()
#	shape.radius=rad

	instance.body.mesh= mesh
	instance.add_child(instance.body)
	instance.body.owner = Fowner
#	instance.colision.shape = shape
	return instance
	
	
static func create(Position:Vector3, rad:float, fluidtype, bounds:Vector3, bound_position:Vector3, damp_multiplier:float, Fowner):
	var instance = Particle3D.new() 
	instance.owner= Fowner
	instance.position =  Position
	instance.boundary=bounds
	instance.boundPosition=bound_position
	instance.dampMultiplier=damp_multiplier
	instance.radius=rad
	
#	instance.add_child(instance.colision)
	
	
	var mesh= SphereMesh.new()
	mesh.radius=rad
	mesh.radial_segments=32
	mesh.height=rad*2
	mesh.material = fluidtype
	instance.CurSimMaterial=fluidtype
#	var shape = SphereShape3D.new()
#	shape.radius=rad

	instance.body.mesh= mesh
	instance.add_child(instance.body)
	instance.body.owner = Fowner
#	instance.colision.shape = shape
	return instance
	
	
	
#func create(x:float,y:float,z:float, rad:float, fluidtype, bounds:Vector3, bound_position:Vector3, damp_multiplier:float, Fowner):
#	global_position =  Vector3(x,y,z)
#	boundary=bounds
#	boundPosition=bound_position
#	dampMultiplier=damp_multiplier
#	radius=rad
##	instance.add_child(instance.colision)
#
#
#	var mesh= SphereMesh.new()
#	mesh.radius=rad
#	mesh.radial_segments=32
#	mesh.height=rad*2
#	mesh.material = fluidtype
##	var shape = SphereShape3D.new()
##	shape.radius=rad
#
#	body.mesh= mesh
##	print(get_tree(), owner)
#	add_child(body)
#	body.owner = Fowner
