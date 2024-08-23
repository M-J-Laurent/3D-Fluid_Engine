extends StaticBody3D
class_name Border

var outer := CSGBox3D.new()
var inner := CSGBox3D.new()
#var bottomFace := CollisionShape3D.new()
#var rightFace := CollisionShape3D.new()
#var leftFace := CollisionShape3D.new()
#var forwardFace := CollisionShape3D.new()
#var backwardFace := CollisionShape3D.new()

var border_material = preload("res://materials/BorderMaterial.tres")
var border_physics = preload("res://materials/PhysicsFloor.tres")

# Called when the node enters the scene tree for the first time.
func _ready():
	physics_material_override= border_physics
	add_child(outer)
	outer.add_child(inner)
#	add_child(bottomFace)
#	add_child(rightFace)
#	add_child(leftFace)
#	add_child(forwardFace)
#	add_child(backwardFace)
	
	outer.material = border_material
	inner.material = border_material
#	bottomFace.shape = BoxShape3D.new()
#	rightFace.shape = BoxShape3D.new()
#	leftFace.shape = BoxShape3D.new()
#	forwardFace.shape = BoxShape3D.new()
#	backwardFace.shape = BoxShape3D.new()
	
	
	
	outer.global_position=Vector3.ZERO
	inner.global_position=Vector3(0,0.1,0)
#	bottomFace.global_position=Vector3(0,-0.9,0)
#	rightFace.global_position=Vector3(2.5,0,0)
#	leftFace.global_position=Vector3(-2.5,0,0)
#	forwardFace.global_position=Vector3(0,0,-2.5)
#	backwardFace.global_position=Vector3(0,0,2.5)

	outer.size= Vector3(5,2,5)
	inner.size= Vector3(4.6,1.8,4.6)
#	bottomFace.shape.size=Vector3(4.8,0.5,4.8)
#	rightFace.shape.size=Vector3(0.2,2,4.8)
#	leftFace.shape.size=Vector3(0.2,2,4.8)
#	forwardFace.shape.size=Vector3(4.8,2,0.2)
#	backwardFace.shape.size=Vector3(4.8,2,0.2)
	
#	inner.use_collision=true
	outer.use_collision=true
	
	inner.operation=2
	pass # Replace with function body.

# Called every frame. 'delta' is the elapsed time since the previous frame.
func _process(delta):
	pass
