#include "sph/interaction.hpp"

namespace sph {

void InteractionQueue::push(const Interaction& it) {
    if (it.type == InteractionType::ATTRACT_REPULSE_UPDATE) {
        for (auto& q : queue_) {
            if (q.type == InteractionType::ATTRACT_REPULSE_UPDATE) {
                q = it;
                return;
            }
        }
    }
    queue_.push_back(it);
}

std::vector<Interaction> InteractionQueue::drain() {
    std::vector<Interaction> out;
    out.swap(queue_);
    return out;
}

}  // namespace sph
