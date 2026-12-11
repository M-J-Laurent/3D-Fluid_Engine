extends SceneTree
## Headless smoke test for the C++ FluidSim extension.
##   godot --headless --path godot --script res://scripts/Tests/fluid_sim_smoke.gd
## Loads scenes/fluid_sim.tscn with the FluidSim node MOVED AND SCALED (render
## scale), runs 120 physics frames (2 s), and checks that the sim is healthy,
## that the scene's FluidProbe nodes are sampling, and that probe positions are
## still in sim metres. Exits non-zero on failure.

const FRAMES := 120
var frames := 0
var fluid


func _initialize():
	if not ClassDB.class_exists("FluidSim"):
		printerr("FAIL: FluidSim class not registered (is godot/bin/fluid_engine.dll built?)")
		quit(1)
		return
	var scene: Node = load("res://scenes/fluid_sim.tscn").instantiate()
	fluid = scene.get_node("FluidSim")
	# Don't record: the scene's log is the user's last interactive session.
	fluid.interaction_log = ""
	# Render scale: show the tank at 1/2 size, shifted. The physics must not change.
	fluid.scale = Vector3(0.5, 0.5, 0.5)
	fluid.position = Vector3(10, 2, -3)
	root.add_child(scene)


func _physics_process(_delta):
	if fluid == null:
		return false
	frames += 1
	if frames < FRAMES:
		return false
	var s: Dictionary = fluid.get_stats()
	print("FluidSim smoke: ", s)
	var ok: bool = s.particles > 0 and s.non_finite == 0 and s.sim_time > 1.9 and s.above_domain == 0
	for probe_name in fluid.get_probe_names():
		var r: Dictionary = fluid.get_probe(probe_name)
		print("probe ", probe_name, ": ", r)
		ok = ok and not r.is_empty() and r.has_sample
	ok = ok and fluid.get_probe_names().size() >= 2
	# The Deep probe sits at local (0, -0.45, 0) under FluidSim: sim coordinates
	# must be exactly that, whatever the node's scale/position.
	var deep: Dictionary = fluid.get_probe("Deep")
	var pos_ok: bool = not deep.is_empty() and deep.position.distance_to(Vector3(0, -0.45, 0)) < 1e-4
	print("render-scale independence: ", "ok" if pos_ok else "WRONG %s" % [deep.get("position")])
	ok = ok and pos_ok
	print("PASS" if ok else "FAIL")
	quit(0 if ok else 1)
	return true
