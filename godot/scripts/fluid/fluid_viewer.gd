extends CharacterBody3D
## Fly-camera for the C++ FluidSim (adapted from Viewer.gd).
##
## WASD move, Space/Ctrl up/down, Shift fast, mouse look (hold Tab to free the mouse).
## 1 = Select tool, 2 = Interact tool. LMB select / attract, RMB repulse.
## P pause, . step 1, Shift+. step 10, C cycle colour mode, R reset, Esc menu.

@export var SPEED = 1.5
@export var VERTICAL_SPEED = 2.0
@export var sprint_multiplier = 3.0
@export var mouse_sense = 0.1

enum Tool { SELECT, INTERACT }
var selected_tool: Tool = Tool.SELECT
var mouse_controls_camera = true
var mouse_button_held = false

@onready var fluid: FluidSim = %FluidSim


func _ready():
	Input.set_mouse_mode(Input.MOUSE_MODE_CAPTURED)


func _ray() -> Dictionary:
	# Same convention as Fluid3D.gd: ray_dir is the camera's basis.z (points back toward the camera).
	return {"ray_origin": global_position, "ray_dir": global_transform.basis.z}


func _queue(type: int, extra: Dictionary = {}):
	var d := _ray()
	d["type"] = type
	d.merge(extra)
	fluid.queue_interaction(d)


func _unhandled_input(event):
	if event is InputEventMouseMotion and mouse_controls_camera:
		rotation_degrees.x = clamp(rotation_degrees.x - event.relative.y * mouse_sense, -90.0, 90.0)
		rotation_degrees.y = wrapf(rotation_degrees.y - event.relative.x * mouse_sense, 0.0, 360.0)

	if event is InputEventKey and event.pressed and not event.echo:
		match event.keycode:
			KEY_1: selected_tool = Tool.SELECT
			KEY_2: selected_tool = Tool.INTERACT
			KEY_C: fluid.cycle_color_mode()
			KEY_R: fluid.reset()

	if event is InputEventMouseButton and mouse_controls_camera:
		var left: bool = event.button_index == MOUSE_BUTTON_LEFT
		var right: bool = event.button_index == MOUSE_BUTTON_RIGHT
		if not (left or right):
			return
		if event.pressed and not mouse_button_held:
			mouse_button_held = true
			if selected_tool == Tool.SELECT and left:
				_queue(FluidSim.SELECT_AT_RAY)
			elif selected_tool == Tool.INTERACT:
				_queue(FluidSim.ATTRACT_REPULSE_START, {"attract": left})
		elif event.is_released():
			if selected_tool == Tool.INTERACT:
				fluid.queue_interaction({"type": FluidSim.ATTRACT_REPULSE_STOP})
			mouse_button_held = false


func _physics_process(_delta):
	var move := Vector3(
		Input.get_action_strength("right") - Input.get_action_strength("left"),
		0.0,
		Input.get_action_strength("back") - Input.get_action_strength("forward"))
	move = move.rotated(Vector3.UP, rotation.y).normalized()
	var speed: float = SPEED * (sprint_multiplier if Input.is_action_pressed("run") else 1.0)
	velocity = move * speed
	if Input.is_action_pressed("jump"):
		velocity.y = VERTICAL_SPEED
	elif Input.is_action_pressed("down"):
		velocity.y = -VERTICAL_SPEED
	move_and_slide()


func _process(_delta):
	if Input.is_action_pressed("tab"):
		mouse_controls_camera = false
		Input.set_mouse_mode(Input.MOUSE_MODE_VISIBLE)
	if Input.is_action_just_released("tab"):
		mouse_controls_camera = true
		Input.set_mouse_mode(Input.MOUSE_MODE_CAPTURED)
	if Input.is_action_just_pressed("menu"):
		get_tree().change_scene_to_file("res://scenes/menu.tscn")
	if selected_tool == Tool.INTERACT and mouse_button_held:
		_queue(FluidSim.ATTRACT_REPULSE_UPDATE)
	if Input.is_action_just_pressed("Pause"):
		fluid.toggle_pause()
	if Input.is_action_just_pressed("step 10"):
		fluid.step(10)
	elif Input.is_action_just_pressed("step 1"):
		fluid.step(1)
