extends Label
## Live stats for the C++ FluidSim (SI units), model-error indicators, probes,
## and the selected particle.

const COLOR_NAMES = ["none", "speed", "pressure", "density", "surface"]  # FluidSim.ColorMode order

@onready var fluid: FluidSim = %FluidSim
@onready var viewer = %Viewer

# Real-time factor: simulated seconds per wall-clock second (1 = real time).
var _speed := 1.0
var _last_sim := -1.0
var _last_wall := 0.0


func _process(_delta):
	var s: Dictionary = fluid.get_stats()
	if s.is_empty():
		text = "FluidSim not running"
		return
	var lines := PackedStringArray()
	lines.append("FPS %d   %s" % [Engine.get_frames_per_second(), "PAUSED" if s.paused else "running"])
	var wall := Time.get_ticks_msec() / 1000.0
	if _last_sim >= 0.0 and wall > _last_wall and not s.paused:
		_speed = lerp(_speed, (s.sim_time - _last_sim) / (wall - _last_wall), 0.05)
	_last_sim = s.sim_time
	_last_wall = wall
	lines.append("t = %.2f s   speed x%.2f   substeps %d   %.2f ms/substep" % [s.sim_time, _speed, s.substeps, s.step_ms])
	lines.append("particles %d  (+%d wall)   neighbors %.1f" % [s.particles, s.wall_particles, s.avg_neighbors])
	lines.append("density avg %.1f kg/m³   pressure avg %.0f / max %.0f Pa" % [s.avg_density, s.avg_pressure, s.max_pressure])
	lines.append("max speed %.2f m/s   escaped %d   wall guard %d   volume anchor %d" % [s.max_speed, s.above_domain, s.wall_contacts, s.get("volume_anchor", 0)])
	# Model-error indicators: compression ~ Mach^2; CFL ratio > 1 = step too large.
	# (GDScript's % operator has no %g and no %% escape, so the percent sign is passed as %s.)
	lines.append("compression %.2f%s   Mach %.3f   CFL %.2f%s   energy %.0f J" % [
		100.0 * s.max_compression, "%", s.mach_number, s.cfl_ratio,
		"  (!)" if s.cfl_ratio > 1.0 else "", s.energy])
	lines.append("accuracy dial %.2f: estimated error vs reality >= %.0f%s (provisional)" % [
		s.accuracy_dial, 100.0 * s.estimated_error, "%"])
	lines.append("colour: %s   tool: %s" % [COLOR_NAMES[s.color_mode], ["select", "interact"][viewer.selected_tool]])

	for probe_name in fluid.get_probe_names():
		var r: Dictionary = fluid.get_probe(probe_name)
		if r.is_empty() or not r.has_sample:
			continue
		var line := "probe %s: p %.0f Pa (mean %.0f ± %.0f)  ρ %.1f  cov %.2f" % [
			probe_name, r.pressure, r.mean_pressure, r.sem_pressure, r.density, r.coverage]
		if r.has_reference:
			line += "   ref %.0f → err %+.1f%s" % [r.reference, 100.0 * r.relative_error, "%"]
		lines.append(line)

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
