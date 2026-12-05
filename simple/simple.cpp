#include <bit>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <limits>
#include <string>

#include "simple.h"

char *simple_dtoa(double x, char *buffer)
{
    char temp[64];

    for (int precision = 1;
         precision <= std::numeric_limits<double>::max_digits10;
         ++precision)
    {
        std::snprintf(temp, sizeof(temp), "%.*g", precision, x);

        double parsed = std::strtod(temp, nullptr);

        uint64_t parsed_bits;
        std::memcpy(&parsed_bits, &parsed, sizeof(parsed_bits));

        uint64_t original_bits;
        std::memcpy(&original_bits, &x, sizeof(original_bits));

        if (parsed_bits == original_bits)
        {
            size_t len = std::strlen(temp);
            std::memcpy(buffer, temp, len);
            return buffer + len;
        }
    }

    size_t len = std::strlen(temp);
    std::memcpy(buffer, temp, len);
    return buffer + len;
}