extends CSGSphere3D

var hi = preload("res://materials/water.tres")
# Called when the node enters the scene tree for the first time.
func _ready():
	global_position = Vector3(0.01,0,-1)
	radius = 0.01
	material=hi
	
	pass # Replace with function body.


# Called every frame. 'delta' is the elapsed time since the previous frame.
func _process(delta):
	pass
