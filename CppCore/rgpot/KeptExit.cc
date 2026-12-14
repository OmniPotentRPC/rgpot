// MIT License
// Copyright 2023--present rgpot developers

#include "rgpot/KeptPotential.hpp"

#if defined(__APPLE__)

namespace {

pthread_key_t g_key = 0;

void destroy_nodes(void *raw) {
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
