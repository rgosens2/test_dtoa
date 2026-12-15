#include <cfloat>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <vector>

static std::uint64_t to_bits(double v) {
  std::uint64_t bits = 0;
  std::memcpy(&bits, &v, sizeof(bits));
  return bits;
}

static double from_bits(std::uint64_t bits) {
  double v = 0.0;
  std::memcpy(&v, &bits, sizeof(v));
  return v;
}

static bool roundtrip(std::uint64_t bits, bool print_failures = true) {
  double in = from_bits(bits);

  char buf[64];
  std::snprintf(buf, sizeof(buf), "%.17g", in);

  double out = std::strtod(buf, nullptr);
  std::uint64_t out_bits = to_bits(out);

  bool ok = (out_bits == bits);
  if (!ok && print_failures) {
    std::fprintf(stderr, "FAIL bits=0x%016llx in=%a out=%a str=\"%s\"\n",
                 (unsigned long long)bits, in, out, buf);
  }
  return ok;
}

int main() {
  constexpr std::uint64_t kMaxPosBits = 0x7fef'ffff'ffff'ffffULL; // DBL_MAX
  constexpr std::uint64_t kSubnormalMaxBits = 0x000f'ffff'ffff'ffffULL;
  constexpr std::uint64_t kMinNormalBits = 0x0010'0000'0000'0000ULL;

  std::vector<std::uint64_t> targets;
  targets.reserve(200'000);

  // 1. Key boundaries & special points
  const std::uint64_t boundaries[] = {
      0x0000'0000'0000'0000ULL, // +0.0
      0x0000'0000'0000'0001ULL, // smallest positive subnormal
      kSubnormalMaxBits,        // largest positive subnormal
      kMinNormalBits - 1ULL,    // largest positive subnormal (explicit)
      kMinNormalBits,           // smallest positive normal (DBL_TRUE_MIN / DBL_MIN)
      kMinNormalBits + 1ULL,
      0x3ff0'0000'0000'0000ULL, // 1.0
      0x3ff0'0000'0000'0001ULL, // 1.0 + epsilon
      0x3fef'ffff'ffff'ffffULL, // just below 1.0
      kMaxPosBits - 1ULL,
      kMaxPosBits,              // DBL_MAX
  };
  for (std::uint64_t b : boundaries) {
    targets.push_back(b);
  }

  // 2. Subnormal sweep (first 10,000 subnormals)
  for (std::uint64_t b = 1; b <= 10'000ULL && b <= kSubnormalMaxBits; ++b) {
    targets.push_back(b);
  }

  // 3. Exponent-boundary neighbors (around every 2^52 step in mantissa/exponent)
  for (std::uint64_t exp = 1; exp < 0x7ffULL; exp += 16ULL) {
    std::uint64_t base = exp << 52;
    for (std::uint64_t offset = 0; offset < 16ULL; ++offset) {
      if (base + offset <= kMaxPosBits) {
        targets.push_back(base + offset);
      }
      if (base > offset + 1) {
        targets.push_back(base - 1ULL - offset);
      }
    }
  }

  // 4. Uniform random finite positive bit patterns
  std::mt19937_64 rng(20261215ULL);
  std::uniform_int_distribution<std::uint64_t> dist(0ULL, kMaxPosBits);
  for (int i = 0; i < 100'000; ++i) {
    targets.push_back(dist(rng));
  }

  std::uint64_t failures = 0;
  for (std::uint64_t b : targets) {
    if (!roundtrip(b)) {
      ++failures;
    }
  }

  std::printf("Tested %zu bit patterns | Failures: %llu\n",
              targets.size(), (unsigned long long)failures);
  return failures == 0 ? 0 : 1;
}