extends RigidBody3D
class_name particle

var body = CSGSphere3D.new()
var colision = CollisionShape3D.new()
var gravConstant = 9.8

func _ready():
	
	pass # Replace with function body.


func _process(delta):
	#position.y-= gravConstant
	linear_velocity=Vector3.ZERO
	global_position+=linear_velocity
	pass


static func create(x,y,z, rad, type):
	var instance = particle.new() 
	instance.position =  Vector3(x,y,z)
	instance.add_child(instance.body)
	instance.body.add_child(instance.colision)
	#instance.body.position = instance.position
	instance.body.radius=rad
	instance.body.material = type
	
	var shape = SphereShape3D.new()
	shape.radius=rad
	
	instance.colision.shape = shape
	#instance.colision.position = instance.position
	return instance
# Called when the node enters the scene tree for the first time.
