extends RigidBody3D
class_name particle

var body = CSGSphere3D.new()
var colision = CollisionShape3D.new()
var gravConstant = 9.8

func _ready():
	
	pass # Replace with function body.


func _process(delta):
	#position.y-= gravConstant
	
	pass


static func create(x,y,z, rad, fluidtype, materialPhysics):
	var instance = particle.new() 
	instance.physics_material_override = materialPhysics
	instance.position =  Vector3(x,y,z)
	instance.add_child(instance.body)
	instance.body.add_child(instance.colision)
	instance.body.radius=rad
	instance.body.material = fluidtype
	
	var shape = SphereShape3D.new()
	shape.radius=rad
	
	instance.colision.shape = shape
	return instance
# Called when the node enters the scene tree for the first time.
