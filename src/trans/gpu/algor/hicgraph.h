// (C) Copyright 2026- NVIDIA.
// Licensed under the Apache License, Version 2.0.
#pragma once

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include "abor1.h"

// Callers cache the choice on first use. An unset variable preserves the build
// default; requesting graphs cannot enable support omitted at configure time.
inline bool hicgraph_enabled(const char *name, bool available) {
  const char *value = std::getenv(name);
  bool enabled = available;
  if (value) {
    if (std::strcmp(value, "graph") == 0)
      enabled = true;
    else if (std::strcmp(value, "no_graph") == 0)
      enabled = false;
    else {
      std::fprintf(stderr, "%s: expected graph or no_graph, got '%s'\n", name, value);
      ABOR1("Invalid runtime graph selection");
    }
  }
  if (enabled && !available) {
    std::fprintf(stderr, "%s=graph requires graph support in this build\n", name);
    ABOR1("Requested graph support is unavailable");
  }
  std::printf("%s=%s\n", name, enabled ? "graph" : "no_graph");
  return enabled;
}
