
extends CharacterBody3D

@export var SPEED = 1.0
@export var JUMP_VELOCITY = 3
@export var mouse_sense =0.1
@export var sprint_multiplier = 2
var mouseControlsCamera=true
var selectedTool="Select"
var distanceToInteract=null
var canInteract=true
var mouse_button_held=true
@onready var crosshair=%Crosshair
@onready var Fluid:Fluid3D= %Fluid3D as Fluid3D
@onready var selectLabels=%ParticleStatsContainer




# Get the gravity from the project settings to be synced with RigidBody nodes.
var gravity = ProjectSettings.get_setting("physics/3d/default_gravity")

func _ready():
	Input.set_mouse_mode(Input.MOUSE_MODE_CAPTURED)
	Fluid.selection_changed.connect(_on_selection_changed)
	pass
	

func SelectParticle():
	Fluid.queue_interaction({
		"type": Fluid.InteractionType.SELECT_AT_RAY,
		"ray_origin": global_position,
		"ray_dir": global_transform.basis.z
	})

func InteractWithParticles(attract: bool):
	Fluid.queue_interaction({
		"type": Fluid.InteractionType.ATTRACT_REPULSE_START,
		"ray_origin": global_position,
		"ray_dir": global_transform.basis.z,
		"attract": attract
	})

#
func _unhandled_input(event):
	if event is InputEventMouseMotion and mouseControlsCamera:
		rotation_degrees.x -= event.relative.y * mouse_sense
		rotation_degrees.x = clamp(rotation_degrees.x, -90.0, 90.0)
		rotation_degrees.y -= event.relative.x * mouse_sense
		rotation_degrees.y = wrapf(rotation_degrees.y, 0.0, 360.0)
	if event is InputEventMouseButton and mouseControlsCamera:
		if event.get_button_index() == 1:  # Left mouse button
			if event.is_pressed() and not mouse_button_held:
				# Only trigger if it's the first press
				mouse_button_held=true
				if selectedTool == "Select":
					SelectParticle()
				if selectedTool == "Interact":
					InteractWithParticles(true)
					
			if event.is_released():
				if selectedTool == "Interact":
					Fluid.queue_interaction({ "type": Fluid.InteractionType.ATTRACT_REPULSE_STOP})
				mouse_button_held = false  # Reset on release

		elif event.get_button_index() == 2:  # Right mouse button
			if event.is_pressed() and not mouse_button_held:
				mouse_button_held = true
				if selectedTool == "Interact":
					InteractWithParticles(false)
						
			if event.is_released():
				if selectedTool == "Interact":
					Fluid.queue_interaction({ "type": Fluid.InteractionType.ATTRACT_REPULSE_STOP})
				mouse_button_held = false  # Reset on release
		
			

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

	# Handle Jump.
	if Input.is_action_pressed("jump"):
		velocity.y = JUMP_VELOCITY
	if Input.is_action_pressed("down"):
		velocity.y = -JUMP_VELOCITY
	if Input.is_action_pressed("run"):
		velocity.x = move_direction.x * SPEED * JUMP_VELOCITY
		velocity.z = move_direction.z * SPEED * JUMP_VELOCITY

	move_and_slide()

func _process(delta):
	if Input.is_action_pressed("tab"):
		crosshair.set_invisible()
		mouseControlsCamera=false
		Input.set_mouse_mode(Input.MOUSE_MODE_VISIBLE)
	if Input.is_action_just_released("tab"):
		crosshair.set_to_visible()
		mouseControlsCamera=true
		Input.set_mouse_mode(Input.MOUSE_MODE_CAPTURED)
	if Input.is_action_just_pressed("menu"):
		get_tree().change_scene_to_file("res://scenes/menu.tscn")
	if selectedTool == "Interact" and mouse_button_held:
		Fluid.queue_interaction({
		"type": Fluid.InteractionType.ATTRACT_REPULSE_UPDATE,
		"ray_origin": global_position,
		"ray_dir": global_transform.basis.z
		})
	if Input.is_action_just_pressed("Pause"): Fluid.toggle_pause()
	if Input.is_action_just_pressed("step 1"): Fluid.step(1)
	if Input.is_action_just_pressed("step 10"): Fluid.step(10)

func _on_tool_margin_container_update_tool(Tool):
	selectedTool=Tool
	pass

func _on_selection_changed(particle_idx: int):
	if particle_idx == -1:
		selectLabels.Show_Particle_Data(null)
	else:
		selectLabels.Show_Particle_Data(Fluid.allParticles[particle_idx])
	
	
