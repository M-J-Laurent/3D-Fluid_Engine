@tool
extends Node2D
class_name Border2D

var bottomFace := MeshInstance2D.new()
var topFace := MeshInstance2D.new()
var rightFace := MeshInstance2D.new()
var leftFace := MeshInstance2D.new()


var border_material = preload("res://materials/BorderMaterial.tres")


# Called when the node enters the scene tree for the first time.
func _ready():
	bottomFace.mesh = QuadMesh.new()
	topFace.mesh = QuadMesh.new()
	rightFace.mesh = QuadMesh.new()
	leftFace.mesh = QuadMesh.new()
	
	bottomFace.mesh.size.x = 5.2
	bottomFace.mesh.size.y = 0.2
	
	topFace.mesh.size.x = 5.2
	topFace.mesh.size.y = 0.2
	
	rightFace.mesh.size.x = 0.2
	rightFace.mesh.size.y = 4.8
	
	leftFace.mesh.size.x = 0.2
	leftFace.mesh.size.y = 4.8

	bottomFace.global_position = Vector2(0,-2.5)
	topFace.global_position = Vector2(0, 2.5)
	rightFace.global_position = Vector2(2.5,0)
	leftFace.global_position = Vector2(-2.5,0)
	

	
	add_child(bottomFace)
	add_child(topFace)
	add_child(rightFace)
	add_child(leftFace)
	
	bottomFace.owner = get_tree().edited_scene_root
	topFace.owner = get_tree().edited_scene_root
	rightFace.owner = get_tree().edited_scene_root
	leftFace.owner = get_tree().edited_scene_root
	

	pass # Replace with function body.

# Called every frame. 'delta' is the elapsed time since the previous frame.
func _process(delta):
	pass

