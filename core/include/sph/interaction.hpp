#pragma once
// Typed interaction commands. They are queued at any time and drained at the
// top of each simulation step, so results are deterministic.
//
// Ray convention matches Fluid3D.gd: ray_dir points from the scene back
// toward the camera (a Godot camera's basis.z), so the interaction target
// sits at ray_origin - ray_dir * distance.

#include <vector>

#include "sph/vec3.hpp"

namespace sph {

enum class InteractionType {
    SELECT_AT_RAY,           // select particle nearest the ray
    CLEAR_SELECTION,
    ATTRACT_REPULSE_START,   // begin force field at the ray hit
    ATTRACT_REPULSE_UPDATE,  // move the force field (coalesced in the queue)
    ATTRACT_REPULSE_STOP,
};

struct Interaction {
    InteractionType type = InteractionType::CLEAR_SELECTION;
    Vec3 ray_origin{};
    Vec3 ray_dir{};
    bool attract = true;
};

struct InteractionState {
    bool active = false;           // Fluid3D interactData[0]
    bool attract = true;           // interactData[1]
    Vec3 target{};                 // interactData[3]
    real attract_repulse_distance = 0;
    int selectedParticleIDX = -1;   // current index (remapped after every particle sort)
    long long selected_id = -1;     // stable particle id of the selection
};

class InteractionQueue {
public:
    // Same coalescing as Fluid3D.queue_interaction: a newer UPDATE replaces a
    // pending UPDATE instead of piling up.
    void push(const Interaction& it);
    std::vector<Interaction> drain();
    bool empty() const { return queue_.empty(); }

private:
    std::vector<Interaction> queue_;
};

}  // namespace sph
