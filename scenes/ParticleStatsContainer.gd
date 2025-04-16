extends VBoxContainer
@onready var posLabel=%PosData
@onready var velLabel=%VelData
@onready var densLabel=%DensData
@onready var Fluid=%Fluid3D
var selectedParticleIdx=-1

func _ready():
	name="selectedParticleLabels"
	visible=false



func _process(delta):
	if selectedParticleIdx!=-1:
		var data = Fluid.get_Particle_Data(selectedParticleIdx)
		posLabel.text=str(data[0])
		velLabel.text=str(data[1])
		densLabel.text=str(data[2])

#func _on_character_body_3d_select_particle(Particle_idx:int):
#	if Particle_idx!=-1:
#		selectedParticleIdx=Particle_idx
##		Fluid.selectParticle()
#		var data = Fluid.get_Particle_Data(selectedParticleIdx)
#		print()
##		print("hi")
#		posLabel.text=str(data[0])
#		velLabel.text=str(data[1])
#		densLabel.text=str(data[2])
#		visible=true
#	else:
#		Fluid.get_Particle_Data(Particle_idx)
#		visible=false

func Show_Particle_Data(Particle_idx):
	if Particle_idx!=-1:
		selectedParticleIdx=Particle_idx
		var data = Fluid.get_Particle_Data(selectedParticleIdx)
		posLabel.text=str(data[0])
		velLabel.text=str(data[1])
		densLabel.text=str(data[2])
		visible=true
	else:
		Fluid.get_Particle_Data(Particle_idx)
		visible=false
