
extends CharacterBody3D

@export var SPEED = 1.0
@export var JUMP_VELOCITY = 3
@export var mouse_sense =0.1
@export var sprint_multiplier = 2
var mouseControlsCamera=true
var selectedTool="Select"
signal selectParticle
signal StartAttract_Repulse
signal StopAttract_Repulse
signal UpdateAttract_Repulse
var distanceToInteract=null
var canInteract=true
var mouse_button_held=true
@onready var crosshair=%Crosshair
@onready var Fluid= %Fluid3D
@onready var selectLabels=%selectedParticleLabels
#@onready var Fluid= %HashedFluid3D




# Get the gravity from the project settings to be synced with RigidBody nodes.
var gravity = ProjectSettings.get_setting("physics/3d/default_gravity")

func _ready():
	Input.set_mouse_mode(Input.MOUSE_MODE_CAPTURED)
	pass
	


#func SelectParticle():
#	var particles:Array[Particle3D]= Fluid.get_Particle_array()
#	var dirTo= global_transform.basis.z
#	var closest_particle=null
#	for i in len(particles):
#		var dirFrom=particles[i].global_position.direction_to(global_position)
#		var distance=particles[i].global_position.distance_to(global_position)
#		var error = 0.3/distance
#		if closest_particle:
#			if ((dirFrom)-dirTo).length() < error and distance < particles[closest_particle].global_position.distance_to(global_position):
#				closest_particle=i
#		else:
#			if ((dirFrom)-dirTo).length()<error:
#				closest_particle=i
#	if closest_particle:
#		emit_signal("selectParticle", closest_particle)
#	else:
#		emit_signal("selectParticle", -1)
func SelectParticle():
	var SelectedParticle:Particle3D=Fluid.Find_And_Select_Particle(global_transform.basis.z, global_position)
	selectLabels.attready
func InteractWithParticles(mode:bool):
	Fluid.Find_Interact_Point(global_transform.basis.z, global_position)

#func InteractWithParticles(mode:bool):
#	var particles:Array[Particle3D]= Fluid.get_Particle_array()
#	var dirTo= global_transform.basis.z
#	var closest_particle=null
#	for i in len(particles):
#		var dirFrom=particles[i].global_position.direction_to(global_position)
#		var distance=particles[i].global_position.distance_to(global_position)
#		var error = 0.3/distance
#		if closest_particle:
#			if ((dirFrom)-dirTo).length() < error and distance < particles[closest_particle].global_position.distance_to(global_position):
#				closest_particle=i
#		else:
#			if ((dirFrom)-dirTo).length()<error:
#				closest_particle=i
#	if closest_particle:
#		distanceToInteract = particles[closest_particle].global_position.distance_to(global_position)
#		emit_signal("StartAttract_Repulse",mode, -dirTo,distanceToInteract, global_position)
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
				print("Mouse button is not held")
				# Only trigger if it's the first press
				mouse_button_held=true
				if selectedTool == "Select":
					SelectParticle()
				if selectedTool == "Interact":
					InteractWithParticles(true)
					
#			if event.is_pressed() and mouse_button_held:
#				if selectedTool == "Interact":
#					emit_signal("UpdateAttract_Repulse", -global_transform.basis.z, global_position)

			if event.is_released():
				if selectedTool == "Interact":
					emit_signal("StopAttract_Repulse")
				mouse_button_held = false  # Reset on release

		elif event.get_button_index() == 2:  # Right mouse button
			if event.is_pressed() and not mouse_button_held:
				mouse_button_held = true
				if selectedTool == "Interact":
					InteractWithParticles(false)
			
#			if event.is_pressed() and mouse_button_held:
#				if selectedTool == "Interact":
#					emit_signal("UpdateAttract_Repulse", -global_transform.basis.z, global_position)

			if event.is_released():
				if selectedTool == "Interact":
					emit_signal("StopAttract_Repulse")
				mouse_button_held = false  # Reset on release
#		if event.is_pressed():
#			if event.get_button_index() == 1:
#				if canInteract:
#					if selectedTool=="Select":
#						SelectParticle()
#					if selectedTool=="Interact":
#						InteractWithParticles(true)
#					canInteract=false
#				if not canInteract and selectedTool=="Interact":
#					emit_signal("UpdateAttract_Repulse", -global_transform.basis.z, global_position)
#			if event.get_button_index()==2:
#				if canInteract:
#					if selectedTool=="Interact":
#						InteractWithParticles(false)
#					canInteract=false
#		if event.is_released():
#			if selectedTool=="Interact":
#				emit_signal("StopAttract_Repulse")
#			canInteract=true
		
				
			
	
func _physics_process(delta):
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
	if mouse_button_held and selectedTool == "Interact":
		emit_signal("UpdateAttract_Repulse", -global_transform.basis.z, global_position)
	

	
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
	
	
	
