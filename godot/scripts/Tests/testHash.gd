extends Node2D
var particlePositions=[]
var Hashes=[]
var gridHashes=[]
#var Hashes:Array[int]=[]
var numParticles=0
var radius=0.2
var orderOfinacuracy=100
var inacurate_radius=orderOfinacuracy*radius
var rng=RandomNumberGenerator.new()
var fluidType= preload("res://materials/water.tres")
var CircleAffectMesh=MeshInstance2D.new()
var mousePosition=Vector2.ZERO
var smoothingRadius=inacurate_radius*4
var pastGrid:int

func HashPosition(Position:Vector2):
	var mod=-1;
	var CellX:int=abs(int(Position.x/smoothingRadius))
	var CellY:int=abs(int(Position.y/smoothingRadius))
	if Position.x<0 and Position.y<0:
		mod=3
	elif Position.x<0:
		mod=2
	elif Position.y<0:
		mod=1
	else:
		mod=0
	CellX=(CellX*4)
	CellY=(CellY*4)
	var HashValue=((((CellX*9737333)+((CellY)*32479))%(4*numParticles)))+mod
	return HashValue


# Called when the node enters the scene tree for the first time.
func _ready():
	
	var test=[[1,2],[3,4,5]]
	print(test.size())
	var edge=Vector2(-1920/2,-1080/2)
	var l=1920
	var w=1080
	var Fowner = get_tree().edited_scene_root
	numParticles=200
	
	for i in range(numParticles):
		var currentPosition=Vector2(edge.x + rng.randf_range(inacurate_radius,l-(inacurate_radius)), edge.y + rng.randf_range(inacurate_radius,w-(inacurate_radius)))
		var currentHash=HashPosition(currentPosition)
#		print(currentHash)
		if currentHash>particlePositions.size()-1:
			for grid in range(particlePositions.size()-1,currentHash+1):
				particlePositions.append([])
		particlePositions[currentHash].append(currentPosition)
		
		

		
		
func Draw_Grid():
	for i in range((1920/(2*smoothingRadius)+1)):
		draw_line(Vector2(i*smoothingRadius,-1080/2),Vector2(i*smoothingRadius,1080/2),Color.BLACK, 1)
		draw_line(Vector2(-i*smoothingRadius,-1080/2),Vector2(-i*smoothingRadius,1080/2),Color.BLACK, 1)
#		draw_line(Vector2(i*smoothingRadius-1920/2,-1080/2),Vector2(i*smoothingRadius-1920/2,1080/2),Color.BLACK, 1)
		for j in range(1820/(smoothingRadius)):
			var middleOfGrid=Vector2(i*smoothingRadius+smoothingRadius/2, j*smoothingRadius+smoothingRadius/2)
			var NmiddleOfGrid=Vector2(i*smoothingRadius+smoothingRadius/2, -j*smoothingRadius+smoothingRadius/2)
			draw_string(ThemeDB.fallback_font, middleOfGrid, str(HashPosition(middleOfGrid)),1,-1,14,Color.CHARTREUSE)
			draw_string(ThemeDB.fallback_font, -middleOfGrid, str(HashPosition(-middleOfGrid)),1,-1,14,Color.CHARTREUSE)
			draw_string(ThemeDB.fallback_font, NmiddleOfGrid, str(HashPosition(NmiddleOfGrid)),1,-1,14,Color.CHARTREUSE)
			draw_string(ThemeDB.fallback_font, -NmiddleOfGrid, str(HashPosition(-NmiddleOfGrid)),1,-1,14,Color.CHARTREUSE)
#			draw_string(ThemeDB.fallback_font, middleOfGrid, "unknown",0,-1,8,Color.CHARTREUSE)
				
	for i in range((1080/(smoothingRadius))+1):
		draw_line(Vector2(-1920/2,i*smoothingRadius),Vector2(1920/2,i*smoothingRadius),Color.BLACK, 1)
		draw_line(Vector2(-1920/2,-i*smoothingRadius),Vector2(1920/2,-i*smoothingRadius),Color.BLACK, 1)
		
func _draw():
	if not is_inside_tree():
		return
	var interactPosition=get_local_mouse_position()
	var globalInteractPosition=get_global_mouse_position()
	draw_circle(interactPosition, smoothingRadius, Color(0,1,0.5))
	var currentGrid=HashPosition(interactPosition)
	draw_string(ThemeDB.fallback_font, interactPosition, str(currentGrid),1, -1, 16,Color.MAGENTA)
	draw_arc(interactPosition, smoothingRadius, 0, TAU, 100, Color.RED)

	for i in range(particlePositions.size()):
		for j in range(particlePositions[i].size()):
			if currentGrid==i:
				draw_circle(particlePositions[i][j],inacurate_radius,Color.RED)
			else:
				draw_circle(particlePositions[i][j],inacurate_radius,Color.BLUE)
			draw_string(ThemeDB.fallback_font, particlePositions[i][j], str(i),1, -1, 16,Color.WHITE)
	pastGrid=currentGrid
	

#	print(interactPosition)
	Draw_Grid()
	
	
	
	
	
	
	

# Called every frame. 'delta' is the elapsed time since the previous frame.
func _process(delta):
	queue_redraw()
	
	pass
