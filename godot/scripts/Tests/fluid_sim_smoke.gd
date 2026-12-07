extends SceneTree
## Headless smoke test for the C++ FluidSim extension.
##   godot --headless --path godot --script res://scripts/Tests/fluid_sim_smoke.gd
## Loads scenes/fluid_sim.tscn, runs 120 physics frames (2 s), prints stats and
## exits non-zero on failure.

const FRAMES := 120
var frames := 0
var fluid


func _initialize():
	if not ClassDB.class_exists("FluidSim"):
		printerr("FAIL: FluidSim class not registered (is godot/bin/fluid_engine.dll built?)")
		quit(1)
		return
	var scene: Node = load("res://scenes/fluid_sim.tscn").instantiate()
	root.add_child(scene)
	fluid = scene.get_node("FluidSim")


func _physics_process(_delta):
	if fluid == null:
		return false
	frames += 1
	if frames < FRAMES:
		return false
	var s: Dictionary = fluid.get_stats()
	print("FluidSim smoke: ", s)
	var ok: bool = s.particles > 0 and s.non_finite == 0 and s.sim_time > 1.9 and s.above_domain == 0
	print("PASS" if ok else "FAIL")
	quit(0 if ok else 1)
	return true
