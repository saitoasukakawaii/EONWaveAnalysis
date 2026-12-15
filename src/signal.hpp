#pragma once
#include <eonwave/wave.hpp>

namespace eon::wave::detail {
Series prepare(std::span<const double> x, bool smooth);
}
