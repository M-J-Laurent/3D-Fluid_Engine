
extends CharacterBody3D

@export var SPEED = 1.0
@export var JUMP_VELOCITY = 3
@export var mouse_sense =0.1
@export var sprint_multiplier = 2


var menu:bool = false

# Get the gravity from the project settings to be synced with RigidBody nodes.
var gravity = ProjectSettings.get_setting("physics/3d/default_gravity")

func _ready():
	Input.set_mouse_mode(Input.MOUSE_MODE_CAPTURED)
	pass
func _unhandled_input(event):
	if event is InputEventMouseMotion:
		rotation_degrees.x -= event.relative.y * mouse_sense
		rotation_degrees.x = clamp(rotation_degrees.x, -90.0, 90.0)
		
		rotation_degrees.y -= event.relative.x * mouse_sense
		rotation_degrees.y = wrapf(rotation_degrees.y, 0.0, 360.0)
	
func _physics_process(delta):
	var move_direction := Vector3.ZERO
	move_direction.x= Input.get_action_strength("right") - Input.get_action_strength("left")
	move_direction.z= Input.get_action_strength("back") - Input.get_action_strength("forward")
#	print(move_direction.z)
#	move_direction = (transform.basis * Vector3(move_direction.x, 0, move_direction.z)).normalized()
	move_direction = move_direction.rotated(Vector3.UP, rotation.y).normalized()
	velocity.x = move_direction.x * SPEED
	velocity.y = move_direction.y * SPEED
	velocity.z = move_direction.z * SPEED
	# Add the gravity.
	#if not is_on_floor():
	#	velocity.y -= gravity * delta

	# Handle Jump.
	if Input.is_action_pressed("jump"):
		velocity.y = JUMP_VELOCITY
	if Input.is_action_pressed("down"):
		velocity.y = -JUMP_VELOCITY
	if Input.is_action_pressed("run"):
		velocity.x = move_direction.x * SPEED * JUMP_VELOCITY
		velocity.z = move_direction.z * SPEED * JUMP_VELOCITY
#	if Input.is_action_pressed("run") and Input.is_action_pressed("back"):
#		velocity.x = move_direction.x * SPEED  JUMP_VELOCITY
#		velocity.z = move_direction.z * SPEED - JUMP_VELOCITY
	if Input.is_action_just_pressed("menu"):
		if menu:
			Input.set_mouse_mode(Input.MOUSE_MODE_CAPTURED)
			menu=false
		else:
			Input.set_mouse_mode(Input.MOUSE_MODE_VISIBLE)
			menu=true

	# Get the input direction and handle the movement/deceleration.
	# As good practice, you should replace UI actions with custom gameplay actions.
#	var input_dir = Input.get_vector("ui_left", "ui_right", "ui_up", "ui_down")
#	var direction = (transform.basis * Vector3(input_dir.x, 0, input_dir.y)).normalized()
#	if direction:
#		velocity.x = direction.x * SPEED
#		velocity.y = direction.y * SPEED
#		velocity.z = direction.z * SPEED
#	else:
#		velocity.x = move_toward(velocity.x, 0, SPEED)
#		velocity.z = move_toward(velocity.z, 0, SPEED)

	move_and_slide()
