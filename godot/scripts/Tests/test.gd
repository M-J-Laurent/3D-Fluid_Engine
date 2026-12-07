# Disabled: unfinished RenderingDevice compute-shader experiment (didn't parse:
# uniform_set is used but its declaration is commented out). Kept for reference
# for the future GLSL compute port. Not used by any scene.


#var rd= RenderingServer.get_rendering_device()
#var shader_file=preload("res://scripts/3D_scirpts/compute_shader.glsl")
#var shader := rd.shader_create_from_spirv(shader_file.get_spirv())
#var pipeline := rd.compute_pipeline_create(shader)
## Called when the node enters the scene tree for the first time.
#var input_data = PackedFloat32Array([0.9,1.2,0.5]).to_byte_array()
#var storage_buffer :=rd.storage_buffer_create(input_data.size(), input_data)
##var uniform_set := rd.uniform_set_create([parameter_uniform], shader, 0)
#var compute_list := rd.compute_list_begin()

#func _ready():
#	rd.compute_list_bind_compute_pipeline(compute_list,pipeline)
#	rd.compute_list_bind_uniform_set(compute_list,uniform_set,0)
#	rd.compute_list_dispatch(compute_list,32,32,1)
#	rd.compute_list_end()
#	var parameter_uniform := RDUniform.new()
#	parameter_uniform.uniform_type=RenderingDevice.UNIFORM_TYPE_STORAGE_BUFFER
#	parameter_uniform.binding=0
#	parameter_uniform.add_id(storage_buffer)
	
	
#	pass # Replace with function body.


## Called every frame. 'delta' is the elapsed time since the previous frame.
#func _process(delta):
#	pass
