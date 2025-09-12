extends MarginContainer

@onready var select = %SelectTool
@onready var Viewer= %Viewer3D
var selectedbutton="SelectTool"

# Called every frame. 'delta' is the elapsed time since the previous frame.
	
func _process(_delta):
	var group = select.button_group
	var button = group.get_pressed_button()
	if button.name != selectedbutton:
		if button.name == "BoxTool":
			selectedbutton=str(button.name)
#			print(button.name)
			Viewer.selectedTool="Box"
		if button.name == "TriangleTool":
			selectedbutton=str(button.name)
			Viewer.selectedTool="Triangle"
		if button.name == "InteractTool":
			selectedbutton=str(button.name)
			Viewer.selectedTool="Interact"
		if button.name == "SelectTool":
			selectedbutton=str(button.name)
			Viewer.selectedTool="Select"
			
	pass
