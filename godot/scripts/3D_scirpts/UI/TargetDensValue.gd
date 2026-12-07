extends Label

@onready var Fluid = get_node("/root/UI/SubViewportContainer/SubViewport/Simulation3D/Fluid3D")

	
func _process(_delta):
	if Fluid:
		text=str(snapped(Fluid.target_density,0.0001))
