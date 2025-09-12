extends Label

@onready var Fluid = get_node("/root/UI/SubViewportContainer/SubViewport/Simulation3D/Fluid3D")

	
func _process(_delta):
	if Fluid:
		text=str(Fluid.target_density)
	
