extends RigidBody3D
class_name particle

var body = CSGSphere3D.new()
var colision = CollisionShape3D.new()
var gravConstant = 9.8

func _ready():
	print(get_collision_layer_value(1))
	pass # Replace with function body.


func _process(delta):
	#if len(get_colliding_bodies())>0:
	if get_contact_count()>0:
		print(get_contact_count())
		print(get_colliding_bodies())
	
	
	pass


static func create(x,y,z, rad, fluidtype, materialPhysics):
	var instance = particle.new() 
	instance.physics_material_override = materialPhysics
	instance.global_position =  Vector3(x,y,z)
	instance.add_child(instance.body)
	instance.add_child(instance.colision)
	instance.body.material = fluidtype
	instance.body.radius=rad
	
	var shape = SphereShape3D.new()
	shape.radius=rad
	
	instance.colision.shape = shape
	
	instance.continuous_cd=true
#	instance.max_contacts_reported=2
#	instance.contact_monitor=true
#	instance.disable_mode=1
#	instance.DISABLE_MODE_MAKE_STATIC
	return instance
# Called when the node enters the scene tree for the first time.
