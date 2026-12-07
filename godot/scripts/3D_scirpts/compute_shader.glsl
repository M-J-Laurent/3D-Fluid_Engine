#[compute]
#version 450

layout(set =0, binding = 0, std430) readonly buffer parameters{
    float r;
    float g;
    float b;
}
params;

layout(local_size_x=32,local_size_y=32,local_size_z=1) in;

void main(){
    ivec2 uv = ivec2(gl_GloablInvocationID.xy);
}