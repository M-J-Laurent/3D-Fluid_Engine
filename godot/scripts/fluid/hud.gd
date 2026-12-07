extends Label
## Live stats for the C++ FluidSim (SI units) plus the selected particle.

const COLOR_NAMES = ["none", "speed", "pressure", "density"]

@onready var fluid: FluidSim = %FluidSim
@onready var viewer = %Viewer


func _process(_delta):
	var s: Dictionary = fluid.get_stats()
	if s.is_empty():
		text = "FluidSim not running"
		return
	var lines := PackedStringArray()
	lines.append("FPS %d   %s" % [Engine.get_frames_per_second(), "PAUSED" if s.paused else "running"])
	lines.append("t = %.2f s   substeps %d   %.2f ms/substep" % [s.sim_time, s.substeps, s.step_ms])
	lines.append("particles %d  (+%d wall)   neighbors %.1f" % [s.particles, s.wall_particles, s.avg_neighbors])
	lines.append("density avg %.1f kg/m³" % s.avg_density)
	lines.append("pressure avg %.0f Pa   max %.0f Pa" % [s.avg_pressure, s.max_pressure])
	lines.append("max speed %.2f m/s   escaped %d" % [s.max_speed, s.above_domain])
	lines.append("colour: %s   tool: %s" % [COLOR_NAMES[s.color_mode], ["select", "interact"][viewer.selected_tool]])

	var i: int = fluid.get_selected_particle()
	if i >= 0:
		var p: Vector3 = fluid.get_particle_position(i)
		var v: Vector3 = fluid.get_particle_velocity(i)
		lines.append("")
		lines.append("particle %d   neighbors %d" % [i, fluid.get_particle_neighbor_count(i)])
		lines.append("  pos (%.3f, %.3f, %.3f) m" % [p.x, p.y, p.z])
		lines.append("  vel (%.3f, %.3f, %.3f) m/s" % [v.x, v.y, v.z])
		lines.append("  density %.2f kg/m³   pressure %.0f Pa" % [fluid.get_particle_density(i), fluid.get_particle_pressure(i)])

	lines.append("")
	lines.append("1 select  2 interact  LMB/RMB use  C colour  R reset  P pause  . step  Tab mouse  Esc menu")
	text = "\n".join(lines)
