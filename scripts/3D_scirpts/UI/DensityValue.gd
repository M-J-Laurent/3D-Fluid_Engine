extends Label

@onready var Fluid = get_node("/root/UI/SubViewportContainer/SubViewport/Simulation3D/Fluid3D")
#var Fluid=null
#func _ready():
#	await get_tree().process_frame
	
	
func _process(_delta):
	if Fluid:
		text=str(snapped(Fluid.averagedDensity,0.0001))
	
