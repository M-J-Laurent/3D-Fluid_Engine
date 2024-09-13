
@tool
extends Node3D
class_name Border

var outer = CSGBox3D.new()
var inner = CSGBox3D.new()

var border_material = preload("res://materials/BorderMaterial.tres")


# Called when the node enters the scene tree for the first time.
func _ready():
	add_child(outer)
	outer.owner = get_tree().edited_scene_root
	outer.add_child(inner)
	inner.owner = get_tree().edited_scene_root

	outer.material = border_material
	inner.material = border_material
	
	outer.global_position=Vector3.ZERO
	inner.global_position=Vector3(0,0.1,0)

	outer.size= Vector3(5,2,5)
	inner.size= Vector3(4.6,1.8,4.6)

#	outer.use_collision=true
	
	inner.operation=2
	pass # Replace with function body.

# Called every frame. 'delta' is the elapsed time since the previous frame.
func _process(delta):
	pass
