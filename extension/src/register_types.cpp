#include <gdextension_interface.h>

#include <godot_cpp/core/class_db.hpp>
#include <godot_cpp/core/defs.hpp>
#include <godot_cpp/godot.hpp>

#include "fluid_sim.hpp"

using namespace godot;

namespace {

void initialize_fluid_engine(ModuleInitializationLevel level) {
    if (level != MODULE_INITIALIZATION_LEVEL_SCENE) return;
    GDREGISTER_CLASS(FluidSim);
}

void uninitialize_fluid_engine(ModuleInitializationLevel) {}

}  // namespace

extern "C" {
// Entry point named in godot/bin/fluid_engine.gdextension.
GDExtensionBool GDE_EXPORT fluid_engine_library_init(GDExtensionInterfaceGetProcAddress get_proc_address,
                                                     GDExtensionClassLibraryPtr library,
                                                     GDExtensionInitialization* initialization) {
    GDExtensionBinding::InitObject init(get_proc_address, library, initialization);
    init.register_initializer(initialize_fluid_engine);
    init.register_terminator(uninitialize_fluid_engine);
    init.set_minimum_library_initialization_level(MODULE_INITIALIZATION_LEVEL_SCENE);
    return init.init();
}
}
