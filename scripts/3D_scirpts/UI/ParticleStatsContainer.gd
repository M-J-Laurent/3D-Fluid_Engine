extends VBoxContainer
@onready var posLabel=%PosData
@onready var velLabel=%VelData
@onready var densLabel=%DensData
@onready var Fluid=get_node("/root/UI/SubViewportContainer/SubViewport/Simulation3D/Fluid3D")


func _ready():
	visible=false



func _process(_delta):
	if Fluid.selectedParticleIDX!=-1:
		var selectedParticle = Fluid.allParticles[Fluid.selectedParticleIDX]
		posLabel.text=str(selectedParticle.global_position)
		velLabel.text=str(selectedParticle.velocity)
		densLabel.text=str(selectedParticle.density)

func Show_Particle_Data(Particle_idx):
	if Fluid.selectedParticleIDX!=-1:
		var selectedParticle = Fluid.allParticles[Fluid.selectedParticleIDX]
		posLabel.text=str(selectedParticle.global_position)
		velLabel.text=str(selectedParticle.velocity)
		densLabel.text=str(selectedParticle.density)
		visible=true
	else:
		visible=false
