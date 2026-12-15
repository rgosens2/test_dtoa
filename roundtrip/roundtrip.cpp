#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <cstdio>

bool roundtrip(std::uint64_t bits)
{
    double in = 0, out = 0;
    std::memcpy(&in, &bits, sizeof(in));
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.17g", in);
    out = std::strtod(buf, nullptr);
    std::uint64_t out_bits = 0;
    std::memcpy(&out_bits, &out, sizeof(out_bits));
    bool ok = (out_bits == bits);
    std::printf("0x%016llx in=%e out=%e %s\n",
                (unsigned long long)bits, in, out, ok ? "OK" : "FAIL");
    return ok;
}

int main()
{
    // Largest finite positive IEEE 754 double (DBL_MAX):
    // Decimal: ~1.7976931348623157e+308
    // Bits:    0x7fef'ffff'ffff'ffff
    // Fields:  
    //  sign(1) = 0 (positive), biased exponent(11) = 0x7fe (2046),
    //   mantissa(52) = 0xf'ffff'ffff'ffff
    //
    // Note: +infinity (non-finite) is 0x7ff0'0000'0000'0000.

    //   roundtrip(0x0000'0000'0000'0000);
    //   roundtrip(0x0000'0000'0000'0001);
    //   roundtrip(0x0000'0000'0000'0002);

    const uint64_t bits_dbl_max = 0x7fef'ffff'ffff'ffffULL;
    const uint64_t step = 0x10'000'000'000'000ULL;

    //for (std::uint64_t bits = 0x0000'0000'0000'0000ULL; bits <= bits_dbl_max; bits+=1)
    for (std::uint64_t bits = 0x0000'0000'0000'0001ULL; bits <= bits_dbl_max; bits+=step)
    {
        roundtrip(bits);
    }
    roundtrip(bits_dbl_max);
}