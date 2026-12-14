// MIT License
// Copyright 2023--present rgpot developers

#include "rgpot/KeptPotential.hpp"

#if defined(__APPLE__)
namespace rgpot::nlist::detail {
__attribute__((visibility("hidden"))) void retireLinkcellThread() noexcept;
}

namespace {

pthread_key_t g_key = 0;

void destroy_nodes(void *raw) {
  // Before any kept object runs. A neighbour rebuild from one of those
  // destructors would call linkcell after its thread-locals are gone.
  rgpot::nlist::detail::retireLinkcellThread();
  auto *node = static_cast<rgpot::detail::KeptExitNode *>(raw);
  while (node != nullptr) {
    rgpot::detail::KeptExitNode *next = node->next;
    void (*destroy)(void *) = node->destroy;
    void *object = node->object;
    delete node;
    if (destroy != nullptr) {
      destroy(object);
    }
    node = next;
  }
}

__attribute__((constructor)) void create_kept_exit_key() {
  pthread_key_create(&g_key, destroy_nodes);
}

} // namespace

namespace rgpot::detail {

pthread_key_t keptExitKey() noexcept { return g_key; }

} // namespace rgpot::detail

#endif
