extends MarginContainer

@onready var select = %SelectTool
signal updateTool
var selectedbutton="SelectTool"

# Called every frame. 'delta' is the elapsed time since the previous frame.
	
func _process(delta):
	var group = select.button_group
	var button = group.get_pressed_button()
	if button.name != selectedbutton:
		if button.name == "BoxTool":
			selectedbutton=str(button.name)
#			print(button.name)
			emit_signal("updateTool", "Box")
		if button.name == "TriangleTool":
			selectedbutton=str(button.name)
			emit_signal("updateTool", "Triangle")
		if button.name == "InteractTool":
			selectedbutton=str(button.name)
			emit_signal("updateTool", "Interact")
		if button.name == "SelectTool":
			selectedbutton=str(button.name)
			emit_signal("updateTool", "Select")
			
	pass
