
extends CharacterBody3D

@export var SPEED = 1.0
@export var JUMP_VELOCITY = 3
@export var mouse_sense =0.1
@export var sprint_multiplier = 2
var getMouseInput=true
var selectedTool="Select"
signal selectParticle
signal StartAttract_Repulse
signal StopAttract_Repulse
signal UpdateAttract_Repulse
var interact=false
var distanceToInteract=null
@onready var crosshair=%Crosshair
@onready var Fluid= %Fluid3D



# Get the gravity from the project settings to be synced with RigidBody nodes.
var gravity = ProjectSettings.get_setting("physics/3d/default_gravity")

func _ready():
	Input.set_mouse_mode(Input.MOUSE_MODE_CAPTURED)
	pass
func _unhandled_input(event):
	if event is InputEventMouseMotion and getMouseInput:
		rotation_degrees.x -= event.relative.y * mouse_sense
		rotation_degrees.x = clamp(rotation_degrees.x, -90.0, 90.0)
		rotation_degrees.y -= event.relative.x * mouse_sense
		rotation_degrees.y = wrapf(rotation_degrees.y, 0.0, 360.0)
		if interact==true and selectedTool=="Interact":
			emit_signal("UpdateAttract_Repulse", (global_transform.basis.z*distanceToInteract)+global_position)
	if event is InputEventMouseButton and getMouseInput:
		if event.get_button_index() == 1:
			if event.is_pressed():
				if selectedTool=="Select":
					var particles:Array[Particle3D]= Fluid.get_Particle_array()
					var dirTo= global_transform.basis.z
					var closest_particle=null
					for i in len(particles):
						var dirFrom=particles[i].global_position.direction_to(global_position)
						var distance=particles[i].global_position.distance_to(global_position)
						var error = 0.3/distance
						if closest_particle:
							if ((dirFrom)-dirTo).length() < error and distance < particles[closest_particle].global_position.distance_to(global_position):
								closest_particle=i
						else:
							if ((dirFrom)-dirTo).length()<error:
								closest_particle=i
					if closest_particle:
						emit_signal("selectParticle", closest_particle)
					else:
						emit_signal("selectParticle", -1)
				if selectedTool=="Interact":
					var particles:Array[Particle3D]= Fluid.get_Particle_array()
					var dirTo= global_transform.basis.z
					var closest_particle=null
					for i in len(particles):
						var dirFrom=particles[i].global_position.direction_to(global_position)
						var distance=particles[i].global_position.distance_to(global_position)
						var error = 0.1/distance
						if closest_particle:
							if ((dirFrom)-dirTo).length() < error and distance < particles[closest_particle].global_position.distance_to(global_position):
								closest_particle=i
						else:
							if ((dirFrom)-dirTo).length()<error:
								closest_particle=i
						if closest_particle:
							distanceToInteract = particles[closest_particle].global_position.distance_to(global_position)
							emit_signal("StartAttract_Repulse",1, distanceToInteract*dirTo+global_position)
							interact=true
			if not event.is_pressed():
				if selectedTool=="Interact":
					emit_signal("StopAttract_Repulse")
					
				
			
	
func _physics_process(delta):
	if Input.is_action_pressed("tab"):
		crosshair.set_invisible()
		getMouseInput=false
		Input.set_mouse_mode(Input.MOUSE_MODE_VISIBLE)
	if Input.is_action_just_released("tab"):
		crosshair.set_to_visible()
		getMouseInput=true
		Input.set_mouse_mode(Input.MOUSE_MODE_CAPTURED)
	if Input.is_action_just_pressed("menu"):
		get_tree().change_scene_to_file("res://scenes/menu.tscn")
	

	
	var move_direction := Vector3.ZERO
	move_direction.x= Input.get_action_strength("right") - Input.get_action_strength("left")
	move_direction.z= Input.get_action_strength("back") - Input.get_action_strength("forward")
#	print(move_direction.z)
#	move_direction = (transform.basis * Vector3(move_direction.x, 0, move_direction.z)).normalized()
	move_direction = move_direction.rotated(Vector3.UP, rotation.y).normalized()
	velocity.x = move_direction.x * SPEED
	velocity.y = move_direction.y * SPEED
	velocity.z = move_direction.z * SPEED
	

	# Handle Jump.
	if Input.is_action_pressed("jump"):
		velocity.y = JUMP_VELOCITY
	if Input.is_action_pressed("down"):
		velocity.y = -JUMP_VELOCITY
	if Input.is_action_pressed("run"):
		velocity.x = move_direction.x * SPEED * JUMP_VELOCITY
		velocity.z = move_direction.z * SPEED * JUMP_VELOCITY


	move_and_slide()


func _on_tool_margin_container_update_tool(Tool):
	selectedTool=Tool
	pass
	
	
	
