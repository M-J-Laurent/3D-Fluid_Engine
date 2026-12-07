extends Label


func _process(delta):
	text=str(snapped(pow(delta,-1),0.001))	
