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
var id:int


func select():
#	print("hi")
	var newMaterial = StandardMaterial3D.new()
	newMaterial.albedo_color=Color(0.5,1,1,1)
	newMaterial.emission_enabled=true
	newMaterial.emission=Color(0,0,1,1)
	newMaterial.emission_energy_multiplier=16
	body.mesh.set_material(newMaterial)
func affect():
	var newMaterial = StandardMaterial3D.new()
	newMaterial.albedo_color=Color(0,1,0,1)
	newMaterial.emission_enabled=true
	newMaterial.emission=Color(0,0,1,1)
	newMaterial.emission_energy_multiplier=16
	body.mesh.set_material(newMaterial)
	
func deselect():
	body.mesh.set_material(CurSimMaterial)


#static func create(x:float,y:float,z:float, rad:float, fluidtype, bounds:Vector3, bound_position:Vector3, damp_multiplier:float, Fowner):
#	var instance = Particle3D.new() 
#	instance.owner= Fowner
#	instance.position =  Vector3(x,y,z)
#	instance.boundary=bounds
#	instance.boundPosition=bound_position
#	instance.dampMultiplier=damp_multiplier
#	instance.radius=rad
#
##	instance.add_child(instance.colision)
#
#
#	var mesh= SphereMesh.new()
#	mesh.radius=rad
#	mesh.radial_segments=32
#	mesh.height=rad*2
#	mesh.material = fluidtype
#	instance.CurSimMaterial=fluidtype
##	var shape = SphereShape3D.new()
##	shape.radius=rad
#
#	instance.body.mesh= mesh
#	instance.add_child(instance.body)
#	instance.body.owner = Fowner
##	instance.colision.shape = shape
#	return instance
	
	
static func create(Position:Vector3, rad:float, fluidtype, bounds:Vector3, bound_position:Vector3, damp_multiplier:float, Fowner, id:int):
	var instance = Particle3D.new() 
	instance.owner= Fowner
	instance.position =  Position
	instance.boundary=bounds
	instance.boundPosition=bound_position
	instance.dampMultiplier=damp_multiplier
	instance.radius=rad
	instance.id=id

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


