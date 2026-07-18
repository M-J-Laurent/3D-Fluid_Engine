@tool
extends Node3D
class_name Particle3D

enum HighlightState { NORMAL, SELECTED, NEIGHBOR }

# Shared materials — created once, reused by every particle
static var _selected_material: StandardMaterial3D
static var _neighbor_material: StandardMaterial3D

var body = MeshInstance3D.new()
var CurSimMaterial = null

var gravConstant := 9.8
var velocity := Vector3.ZERO
var radius: float
var boundary: Vector3
var boundPosition: Vector3
var dampMultiplier: float
var density: float
var id: int

var highlight_state: HighlightState = HighlightState.NORMAL


static func _ensure_materials():
	if _selected_material == null:
		_selected_material = StandardMaterial3D.new()
		_selected_material.albedo_color = Color(1.0, 0.1, 0.1, 1)   # bright red
		_selected_material.emission_enabled = true
		_selected_material.emission = Color(1.0, 0.2, 0.2, 1)       # red glow
		_selected_material.emission_energy_multiplier = 8.0
	
	if _neighbor_material == null:
		_neighbor_material = StandardMaterial3D.new()
		_neighbor_material.albedo_color = Color(1.0, 0.9, 0.1, 1)   # yellow
		_neighbor_material.emission_enabled = true
		_neighbor_material.emission = Color(1.0, 0.8, 0.0, 1)       # yellow glow
		_neighbor_material.emission_energy_multiplier = 3.0          # dimmer than selected


func set_highlight_state(new_state: HighlightState):
	if highlight_state == new_state:
		return  # no-op if unchanged — avoids redundant material sets
	highlight_state = new_state
	match new_state:
		HighlightState.NORMAL:
			body.mesh.set_material(CurSimMaterial)
		HighlightState.SELECTED:
			body.mesh.set_material(_selected_material)
		HighlightState.NEIGHBOR:
			body.mesh.set_material(_neighbor_material)


# Legacy wrappers — kept for compatibility with existing callers
func select():   set_highlight_state(HighlightState.SELECTED)
func affect():   set_highlight_state(HighlightState.NEIGHBOR)
func deselect(): set_highlight_state(HighlightState.NORMAL)


static func create(Position: Vector3, rad: float, fluidtype, bounds: Vector3, bound_position: Vector3, damp_multiplier: float, Fowner, id: int):
	_ensure_materials()   # first particle triggers material creation
	
	var instance = Particle3D.new()
	instance.owner = Fowner
	instance.position = Position
	instance.boundary = bounds
	instance.boundPosition = bound_position
	instance.dampMultiplier = damp_multiplier
	instance.radius = rad
	instance.id = id

	var mesh = SphereMesh.new()
	mesh.radius = rad
	mesh.radial_segments = 32
	mesh.height = rad * 2
	mesh.material = fluidtype
	instance.CurSimMaterial = fluidtype

	instance.body.mesh = mesh
	instance.add_child(instance.body)
	instance.body.owner = Fowner
	return instance
