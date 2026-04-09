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
		posLabel.text=str(snapped(selectedParticle.global_position, Vector3(0.0001,0.0001,0.0001)))
		velLabel.text=str(snapped(selectedParticle.velocity, Vector3(0.0001,0.0001,0.0001)))
		densLabel.text=str(snapped(selectedParticle.density, 0.0001))											

func Show_Particle_Data(Particle_idx):
	if Fluid.selectedParticleIDX!=-1:
		var selectedParticle = Fluid.allParticles[Fluid.selectedParticleIDX]
		posLabel.text=str(snapped(selectedParticle.global_position, Vector3(0.0001,0.0001,0.0001)))
		velLabel.text=str(snapped(selectedParticle.velocity, Vector3(0.0001,0.0001,0.0001)))
		densLabel.text=str(snapped(selectedParticle.density, 0.0001))
		visible=true
	else:
		visible=false
