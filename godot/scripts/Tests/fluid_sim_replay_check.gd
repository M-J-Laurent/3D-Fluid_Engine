extends SceneTree
## Record/replay check for FluidSim session logs.
##   godot --headless --path godot --script res://scripts/Tests/fluid_sim_replay_check.gd
## Plays a scripted session (grab water, lift it, drop it, repel, pause + step)
## with interaction_log = ../runs/replay_check.txt, then prints a position
## checksum. `sph_replay runs/replay_check.txt` must end at the same sim time
## with the same checksum (up to floating-point summation order).

const FRAMES := 360
var frames := 0
var fluid


func _initialize():
	if not ClassDB.class_exists("FluidSim"):
		printerr("FAIL: FluidSim class not registered (is godot/bin/fluid_engine.dll built?)")
		quit(1)
		return
	var scene: Node = load("res://scenes/fluid_sim.tscn").instantiate()
	fluid = scene.get_node("FluidSim")
	fluid.interaction_log = "../runs/replay_check.txt"
	root.add_child(scene)


func _ray(look: Vector3) -> Dictionary:
	var cam := Vector3(0.0, 2.0, 4.0)
	# Same convention as the viewer: ray_dir points back toward the camera.
	return {"ray_origin": cam, "ray_dir": (cam - look).normalized()}


func _physics_process(_delta):
	if fluid == null:
		return false
	frames += 1
	var f := frames
	if f == 30:
		var d := _ray(Vector3(0.5, -0.3, 0.0))
		d["type"] = FluidSim.ATTRACT_REPULSE_START
		d["attract"] = true
		fluid.queue_interaction(d)
	elif f > 30 and f < 150:  # lift the grabbed water 1.5 m
		var d := _ray(Vector3(0.5, -0.3 + 1.8 * (f - 30) / 120.0, 0.0))
		d["type"] = FluidSim.ATTRACT_REPULSE_UPDATE
		d["attract"] = true
		fluid.queue_interaction(d)
	elif f == 150:
		var d := _ray(Vector3(0.5, 1.5, 0.0))
		d["type"] = FluidSim.ATTRACT_REPULSE_STOP
		fluid.queue_interaction(d)
	elif f == 220:
		var d := _ray(Vector3(-1.0, -0.5, 0.5))
		d["type"] = FluidSim.ATTRACT_REPULSE_START
		d["attract"] = false
		fluid.queue_interaction(d)
	elif f == 260:
		var d := _ray(Vector3(-1.0, -0.5, 0.5))
		d["type"] = FluidSim.ATTRACT_REPULSE_STOP
		fluid.queue_interaction(d)
	elif f == 280:
		fluid.toggle_pause()
	elif f == 290:
		fluid.step(5)
	elif f == 300:
		fluid.toggle_pause()
	if f < FRAMES:
		return false
	var s: Dictionary = fluid.get_stats()
	var sum := 0.0
	for i in fluid.get_particle_count():
		var p: Vector3 = fluid.get_particle_position(i)
		sum += p.x + 2.0 * p.y + 3.0 * p.z
	print("Godot final: t=%.6f  particles=%d  position checksum %.6f" % [s.sim_time, s.particles, sum])
	quit(0)
	return true
