// C++ port of Raffaello Giulietti's Schubfach algo in Java
// https://github.com/c4f7fcce9cb06515/Schubfach
#include <array>
#include <bit>
#include <cstdint>
#include <cstring>
#include <ostream>
#include <string>
#include <string_view>


#if defined(_MSC_VER) && defined(_M_X64)
#include <intrin.h>
#endif

namespace schubfach_java {

namespace detail {

inline std::uint64_t double_to_raw_bits(double v) noexcept {
    std::uint64_t bits = 0;
    std::memcpy(&bits, &v, sizeof(bits));
    return bits;
}

inline std::int64_t multiply_high(std::int64_t x, std::int64_t y) noexcept {
#if defined(__SIZEOF_INT128__)
    __extension__ using int128 = __int128;
    const auto prod = static_cast<int128>(x) * static_cast<int128>(y);
    return static_cast<std::int64_t>(prod >> 64);
#elif defined(_MSC_VER) && defined(_M_X64)
    std::int64_t high = 0;
    _mul128(x, y, &high);
    return high;
#else
    const bool neg = (x < 0) ^ (y < 0);
    const std::uint64_t ux = x < 0 ? static_cast<std::uint64_t>(~(x - 1)) : static_cast<std::uint64_t>(x);
    const std::uint64_t uy = y < 0 ? static_cast<std::uint64_t>(~(y - 1)) : static_cast<std::uint64_t>(y);

    const std::uint64_t x0 = ux & 0xFFFF'FFFFULL;
    const std::uint64_t x1 = ux >> 32;
    const std::uint64_t y0 = uy & 0xFFFF'FFFFULL;
    const std::uint64_t y1 = uy >> 32;

    const std::uint64_t p00 = x0 * y0;
    const std::uint64_t p01 = x0 * y1;
    const std::uint64_t p10 = x1 * y0;
    const std::uint64_t p11 = x1 * y1;

    const std::uint64_t mid = (p00 >> 32) + (p01 & 0xFFFF'FFFFULL) + (p10 & 0xFFFF'FFFFULL);
    std::uint64_t uhigh = p11 + (p01 >> 32) + (p10 >> 32) + (mid >> 32);

    if (neg) {
        const std::uint64_t low = (p00 & 0xFFFF'FFFFULL) + (mid << 32);
        uhigh = ~uhigh + (low == 0 ? 1ULL : 0ULL);
    }
    return static_cast<std::int64_t>(uhigh);
#endif
}

inline int count_leading_zeros(std::uint64_t x) noexcept {
#if defined(__cpp_lib_bitops) && __cpp_lib_bitops >= 201907L
    return std::countl_zero(x);
#else
    if (x == 0) return 64;
    int n = 0;
    for (int shift = 32; shift > 0; shift >>= 1) {
        if ((x >> shift) == 0) {
            n += shift;
        } else {
            x >>= shift;
        }
    }
    return n;
#endif
}

} // namespace detail

class MathUtils final {
public:
    static constexpr int K_MIN = -324;
    static constexpr int K_MAX = 292;
    static constexpr int H = 17;

    static constexpr std::int64_t pow10(int e) noexcept {
        return POW10[static_cast<std::size_t>(e)];
    }

    static constexpr int flog10pow2(int e) noexcept {
        return static_cast<int>((static_cast<std::int64_t>(e) * C_10) >> Q_10);
    }

    static constexpr int flog10threeQuartersPow2(int e) noexcept {
        return static_cast<int>(((static_cast<std::int64_t>(e) * C_10) + A_10) >> Q_10);
    }

    static constexpr int flog2pow10(int e) noexcept {
        return static_cast<int>((static_cast<std::int64_t>(e) * C_2) >> Q_2);
    }

    static constexpr std::int64_t g1(int k) noexcept {
        return G[static_cast<std::size_t>((k - K_MIN) << 1)];
    }

    static constexpr std::int64_t g0(int k) noexcept {
        return G[static_cast<std::size_t>(((k - K_MIN) << 1) | 1)];
    }

private:
    static constexpr int Q_10 = 41;
    static constexpr std::int64_t C_10 = 661'971'961'083LL;
    static constexpr std::int64_t A_10 = -274'743'187'321LL;

    static constexpr int Q_2 = 38;
    static constexpr std::int64_t C_2 = 913'124'641'741LL;

    MathUtils() = default;

    static constexpr std::array<std::int64_t, 18> POW10{{
        1LL,
        10LL,
        100LL,
        1'000LL,
        10'000LL,
        100'000LL,
        1'000'000LL,
        10'000'000LL,
        100'000'000LL,
        1'000'000'000LL,
        10'000'000'000LL,
        100'000'000'000LL,
        1'000'000'000'000LL,
        10'000'000'000'000LL,
        100'000'000'000'000LL,
        1'000'000'000'000'000LL,
        10'000'000'000'000'000LL,
        100'000'000'000'000'000LL,
    }};

    // RG: Confusing:
    // At /* -324 */ there is stored 10^324  which we use to scale 10^-324 up.
    // At /*  292 */ there is stored 10^-292 which we use to scale 10^292 down.
    static constexpr std::array<std::int64_t, (K_MAX - K_MIN + 1) * 2> G{{
        /* -324 */ static_cast<std::int64_t>(0x4F0C'EDC9'5A71'8DD4ULL), static_cast<std::int64_t>(0x5B01'E8B0'9AA0'D1B5ULL),
        /* -323 */ static_cast<std::int64_t>(0x7E7B'160E'F71C'1621ULL), static_cast<std::int64_t>(0x119C'A780'F767'B5EEULL),
        /* -322 */ static_cast<std::int64_t>(0x652F'44D8'C5B0'11B4ULL), static_cast<std::int64_t>(0x0E16'EC67'2C52'F7F2ULL),
        /* -321 */ static_cast<std::int64_t>(0x50F2'9D7A'37C0'0E29ULL), static_cast<std::int64_t>(0x5812'56B8'F042'5FF5ULL),
        /* -320 */ static_cast<std::int64_t>(0x40C2'1794'F966'71BAULL), static_cast<std::int64_t>(0x79A8'4560'C035'1991ULL),
        /* -319 */ static_cast<std::int64_t>(0x679C'F287'F570'B5F7ULL), static_cast<std::int64_t>(0x75DA'089A'CD21'C281ULL),
        /* -318 */ static_cast<std::int64_t>(0x52E3'F539'9126'F7F9ULL), static_cast<std::int64_t>(0x44AE'6D48'A41B'0201ULL),
        /* -317 */ static_cast<std::int64_t>(0x424F'F761'40EB'F994ULL), static_cast<std::int64_t>(0x36F1'F106'E9AF'34CDULL),
        /* -316 */ static_cast<std::int64_t>(0x6A19'8BCE'CE46'5C20ULL), static_cast<std::int64_t>(0x57E9'81A4'A918'547BULL),
        /* -315 */ static_cast<std::int64_t>(0x54E1'3CA5'71D1'E34DULL), static_cast<std::int64_t>(0x2CBA'CE1D'5413'76C9ULL),
        /* -314 */ static_cast<std::int64_t>(0x43E7'63B7'8E41'82A4ULL), static_cast<std::int64_t>(0x23C8'A4E4'4342'C56EULL),
        /* -313 */ static_cast<std::int64_t>(0x6CA5'6C58'E39C'043AULL), static_cast<std::int64_t>(0x060D'D4A0'6B9E'08B0ULL),
        /* -312 */ static_cast<std::int64_t>(0x56EA'BD13'E949'9CFBULL), static_cast<std::int64_t>(0x1E71'76E6'BC7E'6D59ULL),
        /* -311 */ static_cast<std::int64_t>(0x4588'9743'2107'B0C8ULL), static_cast<std::int64_t>(0x7EC1'2BEB'C9FE'BDE1ULL),
        /* -310 */ static_cast<std::int64_t>(0x6F40'F205'01A5'E7A7ULL), static_cast<std::int64_t>(0x7E01'DFDF'A997'9635ULL),
        /* -309 */ static_cast<std::int64_t>(0x5900'C19D'9AEB'1FB9ULL), static_cast<std::int64_t>(0x4B34'B319'5479'44F7ULL),
        /* -308 */ static_cast<std::int64_t>(0x4733'CE17'AF22'7FC7ULL), static_cast<std::int64_t>(0x55C3'C27A'A9FA'9D93ULL),
        /* -307 */ static_cast<std::int64_t>(0x71EC'7CF2'B1D0'CC72ULL), static_cast<std::int64_t>(0x5606'03F7'765D'C8EAULL),
        /* -306 */ static_cast<std::int64_t>(0x5B23'9728'8E40'A38EULL), static_cast<std::int64_t>(0x7804'CFF9'2B7E'3A55ULL),
        /* -305 */ static_cast<std::int64_t>(0x48E9'45BA'0B66'E93FULL), static_cast<std::int64_t>(0x1337'0CC7'55FE'9511ULL),
        /* -304 */ static_cast<std::int64_t>(0x74A8'6F90'123E'41FEULL), static_cast<std::int64_t>(0x51F1'AE0B'BCCA'881BULL),
        /* -303 */ static_cast<std::int64_t>(0x5D53'8C73'41CB'67FEULL), static_cast<std::int64_t>(0x74C1'5809'63D5'39AFULL),
        /* -302 */ static_cast<std::int64_t>(0x4AA9'3D29'016F'8665ULL), static_cast<std::int64_t>(0x43CD'E007'8310'FAF3ULL),
        /* -301 */ static_cast<std::int64_t>(0x7775'2EA8'024C'0A3CULL), static_cast<std::int64_t>(0x0616'333F'381B'2B1EULL),
        /* -300 */ static_cast<std::int64_t>(0x5F90'F220'01D6'6E96ULL), static_cast<std::int64_t>(0x3811'C298'F9AF'55B1ULL),
        /* -299 */ static_cast<std::int64_t>(0x4C73'F4E6'67DE'BEFEULL), static_cast<std::int64_t>(0x600E'3547'2E25'DE28ULL),
        /* -298 */ static_cast<std::int64_t>(0x7A53'2170'A631'3164ULL), static_cast<std::int64_t>(0x3349'EED8'49D6'303FULL),
        /* -297 */ static_cast<std::int64_t>(0x61DC'1AC0'84F4'2783ULL), static_cast<std::int64_t>(0x42A1'8BE0'3B11'C033ULL),
        /* -296 */ static_cast<std::int64_t>(0x4E49'AF00'6A5C'EC69ULL), static_cast<std::int64_t>(0x1BB4'6FE6'95A7'CCF5ULL),
        /* -295 */ static_cast<std::int64_t>(0x7D42'B19A'43C7'E0A8ULL), static_cast<std::int64_t>(0x2C53'E63D'BC3F'AE55ULL),
        /* -294 */ static_cast<std::int64_t>(0x6435'5AE1'CFD3'1A20ULL), static_cast<std::int64_t>(0x2376'51CA'FCFF'BEAAULL),
        /* -293 */ static_cast<std::int64_t>(0x502A'AF1B'0CA8'E1B3ULL), static_cast<std::int64_t>(0x35F8'416F'30CC'9888ULL),
        /* -292 */ static_cast<std::int64_t>(0x4022'25AF'3D53'E7C2ULL), static_cast<std::int64_t>(0x5E60'3458'F3D6'E06DULL),
        /* -291 */ static_cast<std::int64_t>(0x669D'0918'621F'D937ULL), static_cast<std::int64_t>(0x4A33'86F4'B957'CD7BULL),
        /* -290 */ static_cast<std::int64_t>(0x5217'3A79'E819'7A92ULL), static_cast<std::int64_t>(0x6E8F'9F2A'2DDF'D796ULL),
        /* -289 */ static_cast<std::int64_t>(0x41AC'2EC7'ECE1'2EDBULL), static_cast<std::int64_t>(0x720C'7F54'F17F'DFABULL),
        /* -288 */ static_cast<std::int64_t>(0x6913'7E0C'AE35'17C6ULL), static_cast<std::int64_t>(0x1CE0'CBBB'1BFF'CC45ULL),
        /* -287 */ static_cast<std::int64_t>(0x540F'980A'24F7'4638ULL), static_cast<std::int64_t>(0x171A'3C95'AFFF'D69EULL),
        /* -286 */ static_cast<std::int64_t>(0x433F'ACD4'EA5F'6B60ULL), static_cast<std::int64_t>(0x127B'63AA'F333'1218ULL),
        /* -285 */ static_cast<std::int64_t>(0x6B99'1487'DD65'7899ULL), static_cast<std::int64_t>(0x6A5F'05DE'51EB'5026ULL),
        /* -284 */ static_cast<std::int64_t>(0x5614'106C'B11D'FA14ULL), static_cast<std::int64_t>(0x5518'D17E'A7EF'7352ULL),
        /* -283 */ static_cast<std::int64_t>(0x44DC'D9F0'8DB1'94DDULL), static_cast<std::int64_t>(0x2A7A'4132'1FF2'C2A8ULL),
        /* -282 */ static_cast<std::int64_t>(0x6E2E'2980'E2B5'BAFBULL), static_cast<std::int64_t>(0x5D90'6850'331E'043FULL),
        /* -281 */ static_cast<std::int64_t>(0x5824'EE00'B55E'2F2FULL), static_cast<std::int64_t>(0x6473'86A6'8F4B'3699ULL),
        /* -280 */ static_cast<std::int64_t>(0x4683'F19A'2AB1'BF59ULL), static_cast<std::int64_t>(0x36C2'D21E'D908'F87BULL),
        /* -279 */ static_cast<std::int64_t>(0x70D3'1C29'DDE9'3228ULL), static_cast<std::int64_t>(0x579E'1CFE'280E'5A5DULL),
        /* -278 */ static_cast<std::int64_t>(0x5A42'7CEE'4B20'F4EDULL), static_cast<std::int64_t>(0x2C7E'7D98'200B'7B7EULL),
        /* -277 */ static_cast<std::int64_t>(0x4835'30BE'A280'C3F1ULL), static_cast<std::int64_t>(0x09FE'CAE0'19A2'C932ULL),
        /* -276 */ static_cast<std::int64_t>(0x7388'4DFD'D0CE'064EULL), static_cast<std::int64_t>(0x4331'4499'C29E'0EB6ULL),
        /* -275 */ static_cast<std::int64_t>(0x5C6D'0B31'73D8'050BULL), static_cast<std::int64_t>(0x4F5A'9D47'CEE4'D891ULL),
        /* -274 */ static_cast<std::int64_t>(0x49F0'D5C1'2979'9DA2ULL), static_cast<std::int64_t>(0x72AE'E439'7250'AD41ULL),
        /* -273 */ static_cast<std::int64_t>(0x764E'22CE'A8C2'95D1ULL), static_cast<std::int64_t>(0x377E'39F5'83B4'4868ULL),
        /* -272 */ static_cast<std::int64_t>(0x5EA4'E8A5'53CE'DE41ULL), static_cast<std::int64_t>(0x12CB'6191'3629'D387ULL),
        /* -271 */ static_cast<std::int64_t>(0x4BB7'2084'430B'E500ULL), static_cast<std::int64_t>(0x756F'8140'F821'7605ULL),
        /* -270 */ static_cast<std::int64_t>(0x7925'00D3'9E79'6E67ULL), static_cast<std::int64_t>(0x6F18'CECE'59CF'233CULL),
        /* -269 */ static_cast<std::int64_t>(0x60EA'670F'B1FA'BEB9ULL), static_cast<std::int64_t>(0x3F47'0BD8'47D8'E8FDULL),
        /* -268 */ static_cast<std::int64_t>(0x4D88'5272'F4C8'9894ULL), static_cast<std::int64_t>(0x329F'3CAD'0647'20CAULL),
        /* -267 */ static_cast<std::int64_t>(0x7C0D'50B7'EE0D'C0EDULL), static_cast<std::int64_t>(0x3765'2DE1'A3A5'0143ULL),
        /* -266 */ static_cast<std::int64_t>(0x633D'DA2C'BE71'6724ULL), static_cast<std::int64_t>(0x2C50'F181'4FB7'3436ULL),
        /* -265 */ static_cast<std::int64_t>(0x4F64'AE8A'31F4'5283ULL), static_cast<std::int64_t>(0x3D0D'8E01'0C92'902BULL),
        /* -264 */ static_cast<std::int64_t>(0x7F07'7DA9'E986'EA6BULL), static_cast<std::int64_t>(0x7B48'E334'E0EA'8045ULL),
        /* -263 */ static_cast<std::int64_t>(0x659F'97BB'2138'BB89ULL), static_cast<std::int64_t>(0x4907'1C2A'4D88'669DULL),
        /* -262 */ static_cast<std::int64_t>(0x514C'7962'80FA'2FA1ULL), static_cast<std::int64_t>(0x20D2'7CEE'A46D'1EE4ULL),
        /* -261 */ static_cast<std::int64_t>(0x4109'FAB5'33FB'594DULL), static_cast<std::int64_t>(0x670E'CA58'838A'7F1DULL),
        /* -260 */ static_cast<std::int64_t>(0x680F'F788'532B'C216ULL), static_cast<std::int64_t>(0x0B4A'DD5A'6C10'CB62ULL),
        /* -259 */ static_cast<std::int64_t>(0x533F'F939'DC23'01ABULL), static_cast<std::int64_t>(0x22A2'4AAE'BCDA'3C4EULL),
        /* -258 */ static_cast<std::int64_t>(0x4299'942E'49B5'9AEFULL), static_cast<std::int64_t>(0x354E'A225'63E1'C9D8ULL),
        /* -257 */ static_cast<std::int64_t>(0x6A8F'537D'42BC'2B18ULL), static_cast<std::int64_t>(0x554A'9D08'9FCF'A95AULL),
        /* -256 */ static_cast<std::int64_t>(0x553F'75FD'CEFC'EF46ULL), static_cast<std::int64_t>(0x776E'E406'E63F'BAAEULL),
        /* -255 */ static_cast<std::int64_t>(0x4432'C4CB'0BFD'8C38ULL), static_cast<std::int64_t>(0x5F8B'E99F'1E99'6225ULL),
        /* -254 */ static_cast<std::int64_t>(0x6D1E'07AB'4662'79F4ULL), static_cast<std::int64_t>(0x3279'75CB'6428'9D08ULL),
        /* -253 */ static_cast<std::int64_t>(0x574B'3955'D1E8'6190ULL), static_cast<std::int64_t>(0x2861'2B09'1CED'4A6DULL),
        /* -252 */ static_cast<std::int64_t>(0x45D5'C777'DB20'4E0DULL), static_cast<std::int64_t>(0x06B4'226D'B0BD'D524ULL),
        /* -251 */ static_cast<std::int64_t>(0x6FBC'7259'5E9A'167BULL), static_cast<std::int64_t>(0x2453'6A49'1AC9'5506ULL),
        /* -250 */ static_cast<std::int64_t>(0x5963'8EAD'E548'11FCULL), static_cast<std::int64_t>(0x1D0F'883A'7BD4'4405ULL),
        /* -249 */ static_cast<std::int64_t>(0x4782'D88B'1DD3'4196ULL), static_cast<std::int64_t>(0x4A72'D361'FCA9'D004ULL),
        /* -248 */ static_cast<std::int64_t>(0x726A'F411'C952'028AULL), static_cast<std::int64_t>(0x43EA'EBCF'FAA9'4CD3ULL),
        /* -247 */ static_cast<std::int64_t>(0x5B88'C341'6DDB'353BULL), static_cast<std::int64_t>(0x4FEF'230C'C887'70A9ULL),
        /* -246 */ static_cast<std::int64_t>(0x493A'35CD'F17C'2A96ULL), static_cast<std::int64_t>(0x0CBF'4F3D'6D39'26EEULL),
        /* -245 */ static_cast<std::int64_t>(0x7529'EFAF'E8C6'AA89ULL), static_cast<std::int64_t>(0x6132'1862'485B'717CULL),
        /* -244 */ static_cast<std::int64_t>(0x5DBB'2626'53D2'2207ULL), static_cast<std::int64_t>(0x675B'46B5'06AF'8DFDULL),
        /* -243 */ static_cast<std::int64_t>(0x4AFC'1E85'0FDB'4E6CULL), static_cast<std::int64_t>(0x52AF'6BC4'0559'3E64ULL),
        /* -242 */ static_cast<std::int64_t>(0x77F9'CA6E'7FC5'4A47ULL), static_cast<std::int64_t>(0x377F'12D3'3BC1'FD6DULL),
        /* -241 */ static_cast<std::int64_t>(0x5FFB'0858'6637'6E9FULL), static_cast<std::int64_t>(0x45FF'4242'9634'CABDULL),
        /* -240 */ static_cast<std::int64_t>(0x4CC8'D379'EB5F'8BB2ULL), static_cast<std::int64_t>(0x6B32'9B68'782A'3BCBULL),
        /* -239 */ static_cast<std::int64_t>(0x7ADA'EBF6'4565'AC51ULL), static_cast<std::int64_t>(0x2B84'2BDA'59DD'2C77ULL),
        /* -238 */ static_cast<std::int64_t>(0x6248'BCC5'0451'56A7ULL), static_cast<std::int64_t>(0x3C69'BCAE'AE4A'89F9ULL),
        /* -237 */ static_cast<std::int64_t>(0x4EA0'9704'0374'4552ULL), static_cast<std::int64_t>(0x6387'CA25'583B'A194ULL),
        /* -236 */ static_cast<std::int64_t>(0x7DCD'BE6C'D253'A21EULL), static_cast<std::int64_t>(0x05A6'103B'C05F'68EDULL),
        /* -235 */ static_cast<std::int64_t>(0x64A4'9857'0EA9'4E7EULL), static_cast<std::int64_t>(0x37B8'0CFC'99E5'ED8AULL),
        /* -234 */ static_cast<std::int64_t>(0x5083'AD12'7221'0B98ULL), static_cast<std::int64_t>(0x2C93'3D96'E184'BE08ULL),
        /* -233 */ static_cast<std::int64_t>(0x4069'5741'F4E7'3C79ULL), static_cast<std::int64_t>(0x7075'CADF'1AD0'9807ULL),
        /* -232 */ static_cast<std::int64_t>(0x670E'F203'2171'FA5CULL), static_cast<std::int64_t>(0x4D89'4498'2AE7'59A4ULL),
        /* -231 */ static_cast<std::int64_t>(0x5272'5B35'B45B'2EB0ULL), static_cast<std::int64_t>(0x3E07'6A13'5585'E150ULL),
        /* -230 */ static_cast<std::int64_t>(0x41F5'15C4'9048'F226ULL), static_cast<std::int64_t>(0x64D2'BB42'AAD1'810DULL),
        /* -229 */ static_cast<std::int64_t>(0x6988'22D4'1A0E'503EULL), static_cast<std::int64_t>(0x07B7'9204'4482'6815ULL),
        /* -228 */ static_cast<std::int64_t>(0x546C'E8A9'AE71'D9CBULL), static_cast<std::int64_t>(0x1FC6'0E69'D068'5344ULL),
        /* -227 */ static_cast<std::int64_t>(0x438A'53BA'F1F4'AE3CULL), static_cast<std::int64_t>(0x196B'3EBB'0D20'429DULL),
        /* -226 */ static_cast<std::int64_t>(0x6C10'85F7'E987'7D2DULL), static_cast<std::int64_t>(0x0F11'FDF8'1500'6A94ULL),
        /* -225 */ static_cast<std::int64_t>(0x5673'9E5F'EE05'FDBDULL), static_cast<std::int64_t>(0x58DB'3193'4400'5543ULL),
        /* -224 */ static_cast<std::int64_t>(0x4529'4B7F'F19E'6497ULL), static_cast<std::int64_t>(0x60AF'5ADC'3666'AA9CULL),
        /* -223 */ static_cast<std::int64_t>(0x6EA8'78CC'B5CA'3A8CULL), static_cast<std::int64_t>(0x344B'C493'8A3D'DDC7ULL),
        /* -222 */ static_cast<std::int64_t>(0x5886'C70A'2B08'2ED6ULL), static_cast<std::int64_t>(0x5D09'6A0F'A1CB'17D2ULL),
        /* -221 */ static_cast<std::int64_t>(0x46D2'38D4'EF39'BF12ULL), static_cast<std::int64_t>(0x173A'BB3F'B4A2'7975ULL),
        /* -220 */ static_cast<std::int64_t>(0x7150'5AEE'4B8F'981DULL), static_cast<std::int64_t>(0x0B91'2B99'2103'F588ULL),
        /* -219 */ static_cast<std::int64_t>(0x5AA6'AF25'093F'ACE4ULL), static_cast<std::int64_t>(0x0940'EFAD'B403'2AD3ULL),
        /* -218 */ static_cast<std::int64_t>(0x4885'58EA'6DCC'8A50ULL), static_cast<std::int64_t>(0x0767'2624'9002'88A9ULL),
        /* -217 */ static_cast<std::int64_t>(0x7408'8E43'E2E0'DD4CULL), static_cast<std::int64_t>(0x723E'A36D'B337'410EULL),
        /* -216 */ static_cast<std::int64_t>(0x5CD3'A503'1BE7'1770ULL), static_cast<std::int64_t>(0x5B65'4F8A'F5C5'CDA5ULL),
        /* -215 */ static_cast<std::int64_t>(0x4A42'EA68'E31F'45F3ULL), static_cast<std::int64_t>(0x62B7'72D5'916B'0AEBULL),
        /* -214 */ static_cast<std::int64_t>(0x76D1'770E'3832'0986ULL), static_cast<std::int64_t>(0x0458'B7BC'1BDE'77DDULL),
        /* -213 */ static_cast<std::int64_t>(0x5F0D'F8D8'2CF4'D46BULL), static_cast<std::int64_t>(0x1D13'C630'164B'9318ULL),
        /* -212 */ static_cast<std::int64_t>(0x4C0B'2D79'BD90'A9EFULL), static_cast<std::int64_t>(0x30DC'9E8C'DEA2'DC13ULL),
        /* -211 */ static_cast<std::int64_t>(0x79AB'7BF5'FC1A'A97FULL), static_cast<std::int64_t>(0x0160'FDAE'3104'9351ULL),
        /* -210 */ static_cast<std::int64_t>(0x6155'FCC4'C9AE'EDFFULL), static_cast<std::int64_t>(0x1AB3'FE24'F403'A90EULL),
        /* -209 */ static_cast<std::int64_t>(0x4DDE'63D0'A158'BE65ULL), static_cast<std::int64_t>(0x6229'981D'9002'EDA5ULL),
        /* -208 */ static_cast<std::int64_t>(0x7C97'061A'9BC1'30A2ULL), static_cast<std::int64_t>(0x69DC'2695'B337'E2A1ULL),
        /* -207 */ static_cast<std::int64_t>(0x63AC'04E2'1634'26E8ULL), static_cast<std::int64_t>(0x54B0'1EDE'28F9'821BULL),
        /* -206 */ static_cast<std::int64_t>(0x4FBC'D0B4'DE90'1F20ULL), static_cast<std::int64_t>(0x43C0'18B1'BA61'34E2ULL),
        /* -205 */ static_cast<std::int64_t>(0x7F94'8121'6419'CB67ULL), static_cast<std::int64_t>(0x1F99'C11C'5D68'549DULL),
        /* -204 */ static_cast<std::int64_t>(0x6610'674D'E9AE'3C52ULL), static_cast<std::int64_t>(0x4C7B'00E3'7DED'107EULL),
        /* -203 */ static_cast<std::int64_t>(0x51A6'B90B'2158'3042ULL), static_cast<std::int64_t>(0x09FC'00B5'FE57'4065ULL),
        /* -202 */ static_cast<std::int64_t>(0x4152'2DA2'8113'59CEULL), static_cast<std::int64_t>(0x3B30'0091'9845'CD1DULL),
        /* -201 */ static_cast<std::int64_t>(0x6883'7C37'34EB'C2E3ULL), static_cast<std::int64_t>(0x784C'CDB5'C06F'AE95ULL),
        /* -200 */ static_cast<std::int64_t>(0x539C'635F'5D89'68B6ULL), static_cast<std::int64_t>(0x2D0A'3E2B'0059'5877ULL),
        /* -199 */ static_cast<std::int64_t>(0x42E3'82B2'B13A'BA2BULL), static_cast<std::int64_t>(0x3DA1'CB55'99E1'1393ULL),
        /* -198 */ static_cast<std::int64_t>(0x6B05'9DEA'B52A'C378ULL), static_cast<std::int64_t>(0x629C'7888'F634'EC1EULL),
        /* -197 */ static_cast<std::int64_t>(0x559E'17EE'F755'692DULL), static_cast<std::int64_t>(0x3549'FA07'2B5D'89B1ULL),
        /* -196 */ static_cast<std::int64_t>(0x447E'798B'F911'20F1ULL), static_cast<std::int64_t>(0x1107'FB38'EF7E'07C1ULL),
        /* -195 */ static_cast<std::int64_t>(0x6D97'28DF'F4E8'34B5ULL), static_cast<std::int64_t>(0x01A6'5EC1'7F30'0C68ULL),
        /* -194 */ static_cast<std::int64_t>(0x57AC'20B3'2A53'5D5DULL), static_cast<std::int64_t>(0x4E1E'B234'65C0'09EDULL),
        /* -193 */ static_cast<std::int64_t>(0x4623'4D5C'21DC'4AB1ULL), static_cast<std::int64_t>(0x24E5'5B5D'1E33'3B24ULL),
        /* -192 */ static_cast<std::int64_t>(0x7038'7BC6'9C93'AAB5ULL), static_cast<std::int64_t>(0x216E'F894'FD1E'C506ULL),
        /* -191 */ static_cast<std::int64_t>(0x59C6'C96B'B076'222AULL), static_cast<std::int64_t>(0x4DF2'6077'30E5'6A6CULL),
        /* -190 */ static_cast<std::int64_t>(0x47D2'3ABC'8D2B'4E88ULL), static_cast<std::int64_t>(0x3E5B'805F'5A51'21F0ULL),
        /* -189 */ static_cast<std::int64_t>(0x72E9'F794'1512'1740ULL), static_cast<std::int64_t>(0x63C5'9A32'2A1B'697FULL),
        /* -188 */ static_cast<std::int64_t>(0x5BEE'5FA9'AA74'DF67ULL), static_cast<std::int64_t>(0x0304'7B5B'54E2'BACCULL),
        /* -187 */ static_cast<std::int64_t>(0x498B'7FBA'EEC3'E5ECULL), static_cast<std::int64_t>(0x0269'FC49'10B5'623DULL),
        /* -186 */ static_cast<std::int64_t>(0x75AB'FF91'7E06'3CACULL), static_cast<std::int64_t>(0x6A43'2D41'B455'69FBULL),
        /* -185 */ static_cast<std::int64_t>(0x5E23'32DA'CB38'308AULL), static_cast<std::int64_t>(0x21CF'5767'C377'87FCULL),
        /* -184 */ static_cast<std::int64_t>(0x4B4F'5BE2'3C2C'F3A1ULL), static_cast<std::int64_t>(0x67D9'12B9'692C'6CCAULL),
        /* -183 */ static_cast<std::int64_t>(0x787E'F969'F9E1'85CFULL), static_cast<std::int64_t>(0x595B'5128'A847'1476ULL),
        /* -182 */ static_cast<std::int64_t>(0x6065'9454'C7E7'9E3FULL), static_cast<std::int64_t>(0x6115'DA86'ED05'A9F8ULL),
        /* -181 */ static_cast<std::int64_t>(0x4D1E'1043'D31F'B1CCULL), static_cast<std::int64_t>(0x4DAB'1538'BD9E'2193ULL),
        /* -180 */ static_cast<std::int64_t>(0x7B63'4D39'51CC'4FADULL), static_cast<std::int64_t>(0x62AB'5527'95C9'CF52ULL),
        /* -179 */ static_cast<std::int64_t>(0x62B5'D761'0E3D'0C8BULL), static_cast<std::int64_t>(0x0222'AA86'116E'3F75ULL),
        /* -178 */ static_cast<std::int64_t>(0x4EF7'DF80'D830'D6D5ULL), static_cast<std::int64_t>(0x4E82'2204'DABE'992AULL),
        /* -177 */ static_cast<std::int64_t>(0x7E59'659A'F381'57BCULL), static_cast<std::int64_t>(0x1736'9CD4'9130'F510ULL),
        /* -176 */ static_cast<std::int64_t>(0x6514'5148'C2CD'DFC9ULL), static_cast<std::int64_t>(0x5F5E'E3DD'40F3'F740ULL),
        /* -175 */ static_cast<std::int64_t>(0x50DD'0DD3'CF0B'196EULL), static_cast<std::int64_t>(0x1918'B64A'9A5C'C5CDULL),
        /* -174 */ static_cast<std::int64_t>(0x40B0'D7DC'A5A2'7ABEULL), static_cast<std::int64_t>(0x4746'F83B'AEB0'9E3EULL),
        /* -173 */ static_cast<std::int64_t>(0x6781'5961'0903'F797ULL), static_cast<std::int64_t>(0x253E'59F9'1780'FD2FULL),
        /* -172 */ static_cast<std::int64_t>(0x52CD'E11A'6D9C'C612ULL), static_cast<std::int64_t>(0x50FE'AE60'DF9A'6426ULL),
        /* -171 */ static_cast<std::int64_t>(0x423E'4DAE'BE17'04DBULL), static_cast<std::int64_t>(0x5A65'584D'7FAE'B685ULL),
        /* -170 */ static_cast<std::int64_t>(0x69FD'4917'968B'3AF9ULL), static_cast<std::int64_t>(0x10A2'26E2'65E4'573BULL),
        /* -169 */ static_cast<std::int64_t>(0x54CA'A0DF'ABA2'9594ULL), static_cast<std::int64_t>(0x0D4E'8581'EB1D'1295ULL),
        /* -168 */ static_cast<std::int64_t>(0x43D5'4D7F'BC82'1143ULL), static_cast<std::int64_t>(0x243E'D134'BC17'4211ULL),
        /* -167 */ static_cast<std::int64_t>(0x6C88'7BFF'9403'4ED2ULL), static_cast<std::int64_t>(0x06CA'E854'6025'3682ULL),
        /* -166 */ static_cast<std::int64_t>(0x56D3'9666'1002'A574ULL), static_cast<std::int64_t>(0x6BD5'86A9'E684'2B9BULL),
        /* -165 */ static_cast<std::int64_t>(0x4576'11EB'4002'1DF7ULL), static_cast<std::int64_t>(0x0977'9EEE'5203'5616ULL),
        /* -164 */ static_cast<std::int64_t>(0x6F23'4FDE'CCD0'2FF1ULL), static_cast<std::int64_t>(0x5BF2'97E3'B66B'BCEFULL),
        /* -163 */ static_cast<std::int64_t>(0x58E9'0CB2'3D73'598EULL), static_cast<std::int64_t>(0x165B'ACB6'2B89'63F3ULL),
        /* -162 */ static_cast<std::int64_t>(0x4720'D6F4'FDF5'E13EULL), static_cast<std::int64_t>(0x4516'23C4'EFA1'1CC2ULL),
        /* -161 */ static_cast<std::int64_t>(0x71CE'24BB'2FEF'CECAULL), static_cast<std::int64_t>(0x3B56'9FA1'7F68'2E03ULL),
        /* -160 */ static_cast<std::int64_t>(0x5B0B'5095'BFF3'0BD5ULL), static_cast<std::int64_t>(0x15DE'E61A'CC53'5803ULL),
        /* -159 */ static_cast<std::int64_t>(0x48D5'DA11'665C'0977ULL), static_cast<std::int64_t>(0x2B18'B815'7042'ACCFULL),
        /* -158 */ static_cast<std::int64_t>(0x7489'5CE8'A3C6'758BULL), static_cast<std::int64_t>(0x5E8D'F355'806A'AE18ULL),
        /* -157 */ static_cast<std::int64_t>(0x5D3A'B0BA'1C9E'C46FULL), static_cast<std::int64_t>(0x653E'5C44'66BB'BE7AULL),
        /* -156 */ static_cast<std::int64_t>(0x4A95'5A2E'7D4B'D059ULL), static_cast<std::int64_t>(0x3765'169D'1EFC'9861ULL),
        /* -155 */ static_cast<std::int64_t>(0x7755'5D17'2EDF'B3C2ULL), static_cast<std::int64_t>(0x256E'8A94'FE60'F3CFULL),
        /* -154 */ static_cast<std::int64_t>(0x5F77'7DAC'257F'C301ULL), static_cast<std::int64_t>(0x6ABE'D543'FEB3'F63FULL),
        /* -153 */ static_cast<std::int64_t>(0x4C5F'97BC'EACC'9C01ULL), static_cast<std::int64_t>(0x3BCB'DDCF'FEF6'5E99ULL),
        /* -152 */ static_cast<std::int64_t>(0x7A32'8C61'77AD'C668ULL), static_cast<std::int64_t>(0x5FAC'9619'97F0'975BULL),
        /* -151 */ static_cast<std::int64_t>(0x61C2'09E7'92F1'6B86ULL), static_cast<std::int64_t>(0x7FBD'44E1'465A'12AFULL),
        /* -150 */ static_cast<std::int64_t>(0x4E34'D4B9'425A'BC6BULL), static_cast<std::int64_t>(0x7FCA'9D81'0514'DBBFULL),
        /* -149 */ static_cast<std::int64_t>(0x7D21'545B'9D5D'FA46ULL), static_cast<std::int64_t>(0x32DD'C8CE'6E87'C5FFULL),
        /* -148 */ static_cast<std::int64_t>(0x641A'A9E2'E44B'2E9EULL), static_cast<std::int64_t>(0x5BE4'A0A5'2539'6B32ULL),
        /* -147 */ static_cast<std::int64_t>(0x5015'54B5'836F'587EULL), static_cast<std::int64_t>(0x7CB6'E6EA'842D'EF5CULL),
        /* -146 */ static_cast<std::int64_t>(0x4011'1091'35F2'AD32ULL), static_cast<std::int64_t>(0x3092'5255'368B'25E3ULL),
        /* -145 */ static_cast<std::int64_t>(0x6681'B41B'8984'4850ULL), static_cast<std::int64_t>(0x4DB6'EA21'F0DE'A304ULL),
        /* -144 */ static_cast<std::int64_t>(0x5201'5CE2'D469'D373ULL), static_cast<std::int64_t>(0x57C5'881B'2718'826AULL),
        /* -143 */ static_cast<std::int64_t>(0x419A'B0B5'76BB'0F8FULL), static_cast<std::int64_t>(0x5FD1'39AF'527A'01EFULL),
        /* -142 */ static_cast<std::int64_t>(0x68F7'8122'5791'B27FULL), static_cast<std::int64_t>(0x4C81'F5E5'50C3'364AULL),
        /* -141 */ static_cast<std::int64_t>(0x53F9'341B'7941'5B99ULL), static_cast<std::int64_t>(0x239B'2B1D'DA35'C508ULL),
        /* -140 */ static_cast<std::int64_t>(0x432D'C349'2DCD'E2E1ULL), static_cast<std::int64_t>(0x02E2'88E4'AE91'6A6DULL),
        /* -139 */ static_cast<std::int64_t>(0x6B7C'6BA8'4949'6B01ULL), static_cast<std::int64_t>(0x516A'74A1'174F'10AEULL),
        /* -138 */ static_cast<std::int64_t>(0x55FD'22ED'076D'EF34ULL), static_cast<std::int64_t>(0x4121'F6E7'45D8'DA25ULL),
        /* -137 */ static_cast<std::int64_t>(0x44CA'8257'3924'BF5DULL), static_cast<std::int64_t>(0x1A81'9252'9E47'14EBULL),
        /* -136 */ static_cast<std::int64_t>(0x6E10'D08B'8EA1'322EULL), static_cast<std::int64_t>(0x5D9C'1D50'FD3E'87DDULL),
        /* -135 */ static_cast<std::int64_t>(0x580D'73A2'D880'F4F2ULL), static_cast<std::int64_t>(0x17B0'1773'FDCB'9FE4ULL),
        /* -134 */ static_cast<std::int64_t>(0x4671'294F'139A'5D8EULL), static_cast<std::int64_t>(0x4626'7929'97D6'1984ULL),
        /* -133 */ static_cast<std::int64_t>(0x70B5'0EE4'EC2A'2F4AULL), static_cast<std::int64_t>(0x3D0A'5B75'BFBC'F59FULL),
        /* -132 */ static_cast<std::int64_t>(0x5A2A'7250'BCEE'8C3BULL), static_cast<std::int64_t>(0x4A6E'AF91'6630'C47FULL),
        /* -131 */ static_cast<std::int64_t>(0x4821'F50D'63F2'09C9ULL), static_cast<std::int64_t>(0x21F2'260D'EB5A'36CCULL),
        /* -130 */ static_cast<std::int64_t>(0x7369'8815'6CB6'760EULL), static_cast<std::int64_t>(0x6983'7016'455D'247AULL),
        /* -129 */ static_cast<std::int64_t>(0x5C54'6CDD'F091'F80BULL), static_cast<std::int64_t>(0x6E02'C011'D117'5062ULL),
        /* -128 */ static_cast<std::int64_t>(0x49DD'23E4'C074'C66FULL), static_cast<std::int64_t>(0x719B'CCDB'0DAC'404EULL),
        /* -127 */ static_cast<std::int64_t>(0x762E'9FD4'6721'3D7FULL), static_cast<std::int64_t>(0x68F9'47C4'E2AD'33B0ULL),
        /* -126 */ static_cast<std::int64_t>(0x5E8B'B310'5280'FDFFULL), static_cast<std::int64_t>(0x6D94'396A'4EF0'F627ULL),
        /* -125 */ static_cast<std::int64_t>(0x4BA2'F5A6'A867'3199ULL), static_cast<std::int64_t>(0x3E10'2DEE'A58D'91B9ULL),
        /* -124 */ static_cast<std::int64_t>(0x7904'BC3D'DA3E'B5C2ULL), static_cast<std::int64_t>(0x3019'E317'6F48'E927ULL),
        /* -123 */ static_cast<std::int64_t>(0x60D0'9697'E1CB'C49BULL), static_cast<std::int64_t>(0x4014'B5AC'5907'20ECULL),
        /* -122 */ static_cast<std::int64_t>(0x4D73'ABAC'B4A3'03AFULL), static_cast<std::int64_t>(0x4CDD'5E23'7A6C'1A57ULL),
        /* -121 */ static_cast<std::int64_t>(0x7BEC'45E1'2104'D2B2ULL), static_cast<std::int64_t>(0x47C8'969F'2A46'908AULL),
        /* -120 */ static_cast<std::int64_t>(0x6323'6B1A'80D0'A88EULL), static_cast<std::int64_t>(0x6CA0'787F'5505'406FULL),
        /* -119 */ static_cast<std::int64_t>(0x4F4F'88E2'00A6'ED3FULL), static_cast<std::int64_t>(0x0A19'F9FF'7737'66BFULL),
        /* -118 */ static_cast<std::int64_t>(0x7EE5'A7D0'010B'1531ULL), static_cast<std::int64_t>(0x5CF6'5CCB'F1F2'3DFEULL),
        /* -117 */ static_cast<std::int64_t>(0x6584'8640'00D5'AA8EULL), static_cast<std::int64_t>(0x172B'7D6F'F4C1'CB32ULL),
        /* -116 */ static_cast<std::int64_t>(0x5136'D1CC'CD77'BBA4ULL), static_cast<std::int64_t>(0x78EF'978C'C3CE'3C28ULL),
        /* -115 */ static_cast<std::int64_t>(0x40F8'A7D7'0AC6'2FB7ULL), static_cast<std::int64_t>(0x13F2'DFA3'CFD8'3020ULL),
        /* -114 */ static_cast<std::int64_t>(0x67F4'3FBE'77A3'7F8BULL), static_cast<std::int64_t>(0x3984'9906'1959'E699ULL),
        /* -113 */ static_cast<std::int64_t>(0x5329'CC98'5FB5'FFA2ULL), static_cast<std::int64_t>(0x6136'E0D1'ADE1'8548ULL),
        /* -112 */ static_cast<std::int64_t>(0x4287'D6E0'4C91'994FULL), static_cast<std::int64_t>(0x00F8'B3DA'F181'376DULL),
        /* -111 */ static_cast<std::int64_t>(0x6A72'F166'E0E8'F54BULL), static_cast<std::int64_t>(0x1B27'862B'1C01'F247ULL),
        /* -110 */ static_cast<std::int64_t>(0x5528'C11F'1A53'F76FULL), static_cast<std::int64_t>(0x2F52'D1BC'1667'F506ULL),
        /* -109 */ static_cast<std::int64_t>(0x4420'9A7F'4843'2C59ULL), static_cast<std::int64_t>(0x0C42'4163'451F'F738ULL),
        /* -108 */ static_cast<std::int64_t>(0x6D00'F732'0D38'46F4ULL), static_cast<std::int64_t>(0x7A03'9BD2'0833'2526ULL),
        /* -107 */ static_cast<std::int64_t>(0x5733'F8F4'D760'38C3ULL), static_cast<std::int64_t>(0x7B36'1641'A028'EA85ULL),
        /* -106 */ static_cast<std::int64_t>(0x45C3'2D90'AC4C'FA36ULL), static_cast<std::int64_t>(0x2F5E'7834'8020'BB9EULL),
        /* -105 */ static_cast<std::int64_t>(0x6F9E'AF4D'E07B'29F0ULL), static_cast<std::int64_t>(0x4BCA'59ED'99CD'F8FCULL),
        /* -104 */ static_cast<std::int64_t>(0x594B'BF71'8062'87F3ULL), static_cast<std::int64_t>(0x563B'7B24'7B0B'2D96ULL),
        /* -103 */ static_cast<std::int64_t>(0x476F'CC5A'CD1B'9FF6ULL), static_cast<std::int64_t>(0x11C9'2F50'626F'57ACULL),
        /* -102 */ static_cast<std::int64_t>(0x724C'7A2A'E1C5'CCBDULL), static_cast<std::int64_t>(0x02DB'7EE7'03E5'5912ULL),
        /* -101 */ static_cast<std::int64_t>(0x5B70'61BB'E7D1'7097ULL), static_cast<std::int64_t>(0x1BE2'CBEC'031D'E0DCULL),
        /* -100 */ static_cast<std::int64_t>(0x4926'B496'530D'F3ACULL), static_cast<std::int64_t>(0x164F'0989'9C17'E716ULL),
        /*  -99 */ static_cast<std::int64_t>(0x750A'BA8A'1E7C'B913ULL), static_cast<std::int64_t>(0x3D4B'4275'C68C'A4F0ULL),
        /*  -98 */ static_cast<std::int64_t>(0x5DA2'2ED4'E530'940FULL), static_cast<std::int64_t>(0x4AA2'9B91'6BA3'B726ULL),
        /*  -97 */ static_cast<std::int64_t>(0x4AE8'2577'1DC0'7672ULL), static_cast<std::int64_t>(0x6EE8'7C74'561C'9285ULL),
        /*  -96 */ static_cast<std::int64_t>(0x77D9'D58B'62CD'8A51ULL), static_cast<std::int64_t>(0x3173'FA53'BCFA'8408ULL),
        /*  -95 */ static_cast<std::int64_t>(0x5FE1'77A2'B571'3B74ULL), static_cast<std::int64_t>(0x278F'FB76'30C8'69A0ULL),
        /*  -94 */ static_cast<std::int64_t>(0x4CB4'5FB5'5DF4'2F90ULL), static_cast<std::int64_t>(0x1FA6'62C4'F3D3'87B3ULL),
        /*  -93 */ static_cast<std::int64_t>(0x7ABA'32BB'C986'B280ULL), static_cast<std::int64_t>(0x32A3'D13B'1FB8'D91FULL),
        /*  -92 */ static_cast<std::int64_t>(0x622E'8EFC'A138'8ECDULL), static_cast<std::int64_t>(0x0EE9'742F'4C93'E0E6ULL),
        /*  -91 */ static_cast<std::int64_t>(0x4E8B'A596'E760'723DULL), static_cast<std::int64_t>(0x58BA'C359'0A0F'E71EULL),
        /*  -90 */ static_cast<std::int64_t>(0x7DAC'3C24'A567'1D2FULL), static_cast<std::int64_t>(0x412A'D228'1019'71C9ULL),
        /*  -89 */ static_cast<std::int64_t>(0x6489'C9B6'EAB8'E426ULL), static_cast<std::int64_t>(0x00EF'0E86'7347'8E3BULL),
        /*  -88 */ static_cast<std::int64_t>(0x506E'3AF8'BBC7'1CEBULL), static_cast<std::int64_t>(0x1A58'D86B'8F6C'71C9ULL),
        /*  -87 */ static_cast<std::int64_t>(0x4058'2F2D'6305'B0BCULL), static_cast<std::int64_t>(0x1513'E056'0C56'C16EULL),
        /*  -86 */ static_cast<std::int64_t>(0x66F3'7EAF'04D5'E793ULL), static_cast<std::int64_t>(0x3B53'0089'AD57'9BE2ULL),
        /*  -85 */ static_cast<std::int64_t>(0x525C'6558'D0AB'1FA9ULL), static_cast<std::int64_t>(0x15DC'006E'2446'164FULL),
        /*  -84 */ static_cast<std::int64_t>(0x41E3'8447'0D55'B2EDULL), static_cast<std::int64_t>(0x5E49'99F1'B69E'783FULL),
        /*  -83 */ static_cast<std::int64_t>(0x696C'06D8'1555'EB15ULL), static_cast<std::int64_t>(0x7D42'8FE9'2430'C065ULL),
        /*  -82 */ static_cast<std::int64_t>(0x5456'6BE0'1111'88DEULL), static_cast<std::int64_t>(0x3102'0CBA'835A'3384ULL),
        /*  -81 */ static_cast<std::int64_t>(0x4378'564C'DA74'6D7EULL), static_cast<std::int64_t>(0x5A68'0A2E'CF7B'5C69ULL),
        /*  -80 */ static_cast<std::int64_t>(0x6BF3'BD47'C3ED'7BFDULL), static_cast<std::int64_t>(0x770C'DD17'B25E'FA42ULL),
        /*  -79 */ static_cast<std::int64_t>(0x565C'976C'9CBD'FCCBULL), static_cast<std::int64_t>(0x1270'B0DF'C1E5'9502ULL),
        /*  -78 */ static_cast<std::int64_t>(0x4516'DF8A'16FE'63D5ULL), static_cast<std::int64_t>(0x5B8D'5A4C'9B1E'10CEULL),
        /*  -77 */ static_cast<std::int64_t>(0x6E8A'FF43'57FD'6C89ULL), static_cast<std::int64_t>(0x127B'C3AD'C4FC'E7B0ULL),
        /*  -76 */ static_cast<std::int64_t>(0x586F'329C'4664'56D4ULL), static_cast<std::int64_t>(0x0EC9'6957'D0CA'52F3ULL),
        /*  -75 */ static_cast<std::int64_t>(0x46BF'5BB0'3850'4576ULL), static_cast<std::int64_t>(0x3F07'8779'73D5'0F29ULL),
        /*  -74 */ static_cast<std::int64_t>(0x7132'2C4D'26E6'D58AULL), static_cast<std::int64_t>(0x31A5'A58F'1FBB'4B75ULL),
        /*  -73 */ static_cast<std::int64_t>(0x5A8E'89D7'5252'446EULL), static_cast<std::int64_t>(0x5AEA'EAD8'E62F'6F91ULL),
        /*  -72 */ static_cast<std::int64_t>(0x4872'07DF'750E'9D25ULL), static_cast<std::int64_t>(0x2F22'557A'51BF'8C74ULL),
        /*  -71 */ static_cast<std::int64_t>(0x73E9'A632'54E4'2EA2ULL), static_cast<std::int64_t>(0x1836'EF2A'1C65'AD86ULL),
        /*  -70 */ static_cast<std::int64_t>(0x5CBA'EB5B'771C'F21BULL), static_cast<std::int64_t>(0x2CF8'BF54'E384'8AD2ULL),
        /*  -69 */ static_cast<std::int64_t>(0x4A2F'22AF'927D'8E7CULL), static_cast<std::int64_t>(0x23FA'32AA'4F9D'3BDBULL),
        /*  -68 */ static_cast<std::int64_t>(0x76B1'D118'EA62'7D93ULL), static_cast<std::int64_t>(0x5329'EAAA'18FB'92F8ULL),
        /*  -67 */ static_cast<std::int64_t>(0x5EF4'A747'21E8'6476ULL), static_cast<std::int64_t>(0x0F54'BBBB'472F'A8C6ULL),
        /*  -66 */ static_cast<std::int64_t>(0x4BF6'EC38'E7ED'1D2BULL), static_cast<std::int64_t>(0x25DD'62FC'38F2'ED6CULL),
        /*  -65 */ static_cast<std::int64_t>(0x798B'138E'3FE1'C845ULL), static_cast<std::int64_t>(0x22FB'D193'8E51'7BDFULL),
        /*  -64 */ static_cast<std::int64_t>(0x613C'0FA4'FFE7'D36AULL), static_cast<std::int64_t>(0x4F2F'DADC'71DA'C97FULL),
        /*  -63 */ static_cast<std::int64_t>(0x4DC9'A61D'9986'42BBULL), static_cast<std::int64_t>(0x58F3'157D'27E2'3ACCULL),
        /*  -62 */ static_cast<std::int64_t>(0x7C75'D695'C270'6AC5ULL), static_cast<std::int64_t>(0x74B8'2261'D969'F7ADULL),
        /*  -61 */ static_cast<std::int64_t>(0x6391'7877'CEC0'556BULL), static_cast<std::int64_t>(0x1093'4EB4'ADEE'5FBEULL),
        /*  -60 */ static_cast<std::int64_t>(0x4FA7'9393'0BCD'1122ULL), static_cast<std::int64_t>(0x4075'D890'8B25'1965ULL),
        /*  -59 */ static_cast<std::int64_t>(0x7F72'85B8'12E1'B504ULL), static_cast<std::int64_t>(0x00BC'8DB4'11D4'F56EULL),
        /*  -58 */ static_cast<std::int64_t>(0x65F5'37C6'7581'5D9CULL), static_cast<std::int64_t>(0x66FD'3E29'A7DD'9125ULL),
        /*  -57 */ static_cast<std::int64_t>(0x5190'F96B'9134'4AE3ULL), static_cast<std::int64_t>(0x6BFD'CB54'864A'DA84ULL),
        /*  -56 */ static_cast<std::int64_t>(0x4140'C789'40F6'A24FULL), static_cast<std::int64_t>(0x6FFE'3C43'9EA2'486AULL),
        /*  -55 */ static_cast<std::int64_t>(0x6867'A5A8'67F1'03B2ULL), static_cast<std::int64_t>(0x7FFD'2D38'FDD0'73DCULL),
        /*  -54 */ static_cast<std::int64_t>(0x5386'1E20'5327'3628ULL), static_cast<std::int64_t>(0x6664'242D'97D9'F64AULL),
        /*  -53 */ static_cast<std::int64_t>(0x42D1'B1B3'75B8'F820ULL), static_cast<std::int64_t>(0x51E9'B68A'DFE1'91D5ULL),
        /*  -52 */ static_cast<std::int64_t>(0x6AE9'1C52'55F4'C034ULL), static_cast<std::int64_t>(0x1CA9'2411'6635'B621ULL),
        /*  -51 */ static_cast<std::int64_t>(0x5587'49DB'77F7'0029ULL), static_cast<std::int64_t>(0x63BA'8341'1E91'5E81ULL),
        /*  -50 */ static_cast<std::int64_t>(0x446C'3B15'F992'6687ULL), static_cast<std::int64_t>(0x6962'029A'7EDA'B201ULL),
        /*  -49 */ static_cast<std::int64_t>(0x6D79'F823'28EA'3DA6ULL), static_cast<std::int64_t>(0x0F03'375D'97C4'5001ULL),
        /*  -48 */ static_cast<std::int64_t>(0x5794'C682'8721'CAEBULL), static_cast<std::int64_t>(0x259C'2C4A'DFD0'4001ULL),
        /*  -47 */ static_cast<std::int64_t>(0x4610'9ECE'D281'6F22ULL), static_cast<std::int64_t>(0x5149'BD08'B30D'0001ULL),
        /*  -46 */ static_cast<std::int64_t>(0x701A'97B1'50CF'1837ULL), static_cast<std::int64_t>(0x3542'C80D'EB48'0001ULL),
        /*  -45 */ static_cast<std::int64_t>(0x59AE'DFC1'0D72'79C5ULL), static_cast<std::int64_t>(0x7768'A00B'22A0'0001ULL),
        /*  -44 */ static_cast<std::int64_t>(0x47BF'1967'3DF5'2E37ULL), static_cast<std::int64_t>(0x7920'8008'E880'0001ULL),
        /*  -43 */ static_cast<std::int64_t>(0x72CB'5BD8'6321'E38CULL), static_cast<std::int64_t>(0x5B67'3341'7400'0001ULL),
        /*  -42 */ static_cast<std::int64_t>(0x5BD5'E313'8281'82D6ULL), static_cast<std::int64_t>(0x7C52'8F67'9000'0001ULL),
        /*  -41 */ static_cast<std::int64_t>(0x4977'E8DC'6867'9BDFULL), static_cast<std::int64_t>(0x16A8'72B9'4000'0001ULL),
        /*  -40 */ static_cast<std::int64_t>(0x758C'A7C7'0D72'92FEULL), static_cast<std::int64_t>(0x5773'EAC2'0000'0001ULL),
        /*  -39 */ static_cast<std::int64_t>(0x5E0A'1FD2'7128'7598ULL), static_cast<std::int64_t>(0x45F6'5568'0000'0001ULL),
        /*  -38 */ static_cast<std::int64_t>(0x4B3B'4CA8'5A86'C47AULL), static_cast<std::int64_t>(0x04C5'1120'0000'0001ULL),
        /*  -37 */ static_cast<std::int64_t>(0x785E'E10D'5DA4'6D90ULL), static_cast<std::int64_t>(0x07A1'B500'0000'0001ULL),
        /*  -36 */ static_cast<std::int64_t>(0x604B'E73D'E483'8AD9ULL), static_cast<std::int64_t>(0x52E7'C400'0000'0001ULL),
        /*  -35 */ static_cast<std::int64_t>(0x4D09'85CB'1D36'08AEULL), static_cast<std::int64_t>(0x0F1F'D000'0000'0001ULL),
        /*  -34 */ static_cast<std::int64_t>(0x7B42'6FAB'61F0'0DE3ULL), static_cast<std::int64_t>(0x31CC'8000'0000'0001ULL),
        /*  -33 */ static_cast<std::int64_t>(0x629B'8C89'1B26'7182ULL), static_cast<std::int64_t>(0x5B0A'0000'0000'0001ULL),
        /*  -32 */ static_cast<std::int64_t>(0x4EE2'D6D4'15B8'5ACEULL), static_cast<std::int64_t>(0x7C08'0000'0000'0001ULL),
        /*  -31 */ static_cast<std::int64_t>(0x7E37'BE20'22C0'914BULL), static_cast<std::int64_t>(0x1340'0000'0000'0001ULL),
        /*  -30 */ static_cast<std::int64_t>(0x64F9'64E6'8233'A76FULL), static_cast<std::int64_t>(0x2900'0000'0000'0001ULL),
        /*  -29 */ static_cast<std::int64_t>(0x50C7'83EB'9B5C'85F2ULL), static_cast<std::int64_t>(0x5400'0000'0000'0001ULL),
        /*  -28 */ static_cast<std::int64_t>(0x409F'9CBC'7C4A'04C2ULL), static_cast<std::int64_t>(0x1000'0000'0000'0001ULL),
        /*  -27 */ static_cast<std::int64_t>(0x6765'C793'FA10'079DULL), static_cast<std::int64_t>(0x0000'0000'0000'0001ULL),
        /*  -26 */ static_cast<std::int64_t>(0x52B7'D2DC'C80C'D2E4ULL), static_cast<std::int64_t>(0x0000'0000'0000'0001ULL),
        /*  -25 */ static_cast<std::int64_t>(0x422C'A8B0'A00A'4250ULL), static_cast<std::int64_t>(0x0000'0000'0000'0001ULL),
        /*  -24 */ static_cast<std::int64_t>(0x69E1'0DE7'6676'D080ULL), static_cast<std::int64_t>(0x0000'0000'0000'0001ULL),
        /*  -23 */ static_cast<std::int64_t>(0x54B4'0B1F'852B'DA00ULL), static_cast<std::int64_t>(0x0000'0000'0000'0001ULL),
        /*  -22 */ static_cast<std::int64_t>(0x43C3'3C19'3756'4800ULL), static_cast<std::int64_t>(0x0000'0000'0000'0001ULL),
        /*  -21 */ static_cast<std::int64_t>(0x6C6B'935B'8BBD'4000ULL), static_cast<std::int64_t>(0x0000'0000'0000'0001ULL),
        /*  -20 */ static_cast<std::int64_t>(0x56BC'75E2'D631'0000ULL), static_cast<std::int64_t>(0x0000'0000'0000'0001ULL),
        /*  -19 */ static_cast<std::int64_t>(0x4563'9182'44F4'0000ULL), static_cast<std::int64_t>(0x0000'0000'0000'0001ULL),
        /*  -18 */ static_cast<std::int64_t>(0x6F05'B59D'3B20'0000ULL), static_cast<std::int64_t>(0x0000'0000'0000'0001ULL),
        /*  -17 */ static_cast<std::int64_t>(0x58D1'5E17'6280'0000ULL), static_cast<std::int64_t>(0x0000'0000'0000'0001ULL),
        /*  -16 */ static_cast<std::int64_t>(0x470D'E4DF'8200'0000ULL), static_cast<std::int64_t>(0x0000'0000'0000'0001ULL),
        /*  -15 */ static_cast<std::int64_t>(0x71AF'D498'D000'0000ULL), static_cast<std::int64_t>(0x0000'0000'0000'0001ULL),
        /*  -14 */ static_cast<std::int64_t>(0x5AF3'107A'4000'0000ULL), static_cast<std::int64_t>(0x0000'0000'0000'0001ULL),
        /*  -13 */ static_cast<std::int64_t>(0x48C2'7395'0000'0000ULL), static_cast<std::int64_t>(0x0000'0000'0000'0001ULL),
        /*  -12 */ static_cast<std::int64_t>(0x746A'5288'0000'0000ULL), static_cast<std::int64_t>(0x0000'0000'0000'0001ULL),
        /*  -11 */ static_cast<std::int64_t>(0x5D21'DBA0'0000'0000ULL), static_cast<std::int64_t>(0x0000'0000'0000'0001ULL),
        /*  -10 */ static_cast<std::int64_t>(0x4A81'7C80'0000'0000ULL), static_cast<std::int64_t>(0x0000'0000'0000'0001ULL),
        /*   -9 */ static_cast<std::int64_t>(0x7735'9400'0000'0000ULL), static_cast<std::int64_t>(0x0000'0000'0000'0001ULL),
        /*   -8 */ static_cast<std::int64_t>(0x5F5E'1000'0000'0000ULL), static_cast<std::int64_t>(0x0000'0000'0000'0001ULL),
        /*   -7 */ static_cast<std::int64_t>(0x4C4B'4000'0000'0000ULL), static_cast<std::int64_t>(0x0000'0000'0000'0001ULL),
        /*   -6 */ static_cast<std::int64_t>(0x7A12'0000'0000'0000ULL), static_cast<std::int64_t>(0x0000'0000'0000'0001ULL),
        /*   -5 */ static_cast<std::int64_t>(0x61A8'0000'0000'0000ULL), static_cast<std::int64_t>(0x0000'0000'0000'0001ULL),
        /*   -4 */ static_cast<std::int64_t>(0x4E20'0000'0000'0000ULL), static_cast<std::int64_t>(0x0000'0000'0000'0001ULL),
        /*   -3 */ static_cast<std::int64_t>(0x7D00'0000'0000'0000ULL), static_cast<std::int64_t>(0x0000'0000'0000'0001ULL),
        /*   -2 */ static_cast<std::int64_t>(0x6400'0000'0000'0000ULL), static_cast<std::int64_t>(0x0000'0000'0000'0001ULL),
        /*   -1 */ static_cast<std::int64_t>(0x5000'0000'0000'0000ULL), static_cast<std::int64_t>(0x0000'0000'0000'0001ULL),
        /*    0 */ static_cast<std::int64_t>(0x4000'0000'0000'0000ULL), static_cast<std::int64_t>(0x0000'0000'0000'0001ULL),
        /*    1 */ static_cast<std::int64_t>(0x6666'6666'6666'6666ULL), static_cast<std::int64_t>(0x3333'3333'3333'3334ULL),
        /*    2 */ static_cast<std::int64_t>(0x51EB'851E'B851'EB85ULL), static_cast<std::int64_t>(0x0F5C'28F5'C28F'5C29ULL),
        /*    3 */ static_cast<std::int64_t>(0x4189'374B'C6A7'EF9DULL), static_cast<std::int64_t>(0x5916'872B'020C'49BBULL),
        /*    4 */ static_cast<std::int64_t>(0x68DB'8BAC'710C'B295ULL), static_cast<std::int64_t>(0x74F0'D844'D013'A92BULL),
        /*    5 */ static_cast<std::int64_t>(0x53E2'D623'8DA3'C211ULL), static_cast<std::int64_t>(0x43F3'E037'0CDC'8755ULL),
        /*    6 */ static_cast<std::int64_t>(0x431B'DE82'D7B6'34DAULL), static_cast<std::int64_t>(0x698F'E692'70B0'6C44ULL),
        /*    7 */ static_cast<std::int64_t>(0x6B5F'CA6A'F2BD'215EULL), static_cast<std::int64_t>(0x0F4C'A41D'811A'46D4ULL),
        /*    8 */ static_cast<std::int64_t>(0x55E6'3B88'C230'E77EULL), static_cast<std::int64_t>(0x3F70'834A'CDAE'9F10ULL),
        /*    9 */ static_cast<std::int64_t>(0x44B8'2FA0'9B5A'52CBULL), static_cast<std::int64_t>(0x4C5A'02A2'3E25'4C0DULL),
        /*   10 */ static_cast<std::int64_t>(0x6DF3'7F67'5EF6'EADFULL), static_cast<std::int64_t>(0x2D5C'D103'96A2'1347ULL),
        /*   11 */ static_cast<std::int64_t>(0x57F5'FF85'E592'557FULL), static_cast<std::int64_t>(0x3DE3'DA69'454E'75D3ULL),
        /*   12 */ static_cast<std::int64_t>(0x465E'6604'B7A8'4465ULL), static_cast<std::int64_t>(0x7E4F'E1ED'D10B'9175ULL),
        /*   13 */ static_cast<std::int64_t>(0x7097'09A1'25DA'0709ULL), static_cast<std::int64_t>(0x4A19'697C'81AC'1BEFULL),
        /*   14 */ static_cast<std::int64_t>(0x5A12'6E1A'84AE'6C07ULL), static_cast<std::int64_t>(0x54E1'2130'67BC'E326ULL),
        /*   15 */ static_cast<std::int64_t>(0x480E'BE7B'9D58'566CULL), static_cast<std::int64_t>(0x43E7'4DC0'52FD'8285ULL),
        /*   16 */ static_cast<std::int64_t>(0x734A'CA5F'6226'F0ADULL), static_cast<std::int64_t>(0x530B'AF9A'1E62'6A6DULL),
        /*   17 */ static_cast<std::int64_t>(0x5C3B'D519'1B52'5A24ULL), static_cast<std::int64_t>(0x426F'BFAE'7EB5'21F1ULL),
        /*   18 */ static_cast<std::int64_t>(0x49C9'7747'490E'AE83ULL), static_cast<std::int64_t>(0x4EBF'CC8B'9890'E7F4ULL),
        /*   19 */ static_cast<std::int64_t>(0x760F'253E'DB4A'B0D2ULL), static_cast<std::int64_t>(0x4ACC'7A78'F41B'0CBAULL),
        /*   20 */ static_cast<std::int64_t>(0x5E72'8432'4908'8D75ULL), static_cast<std::int64_t>(0x223D'2EC7'29AF'3D62ULL),
        /*   21 */ static_cast<std::int64_t>(0x4B8E'D028'3A6D'3DF7ULL), static_cast<std::int64_t>(0x34FD'BF05'BAF2'9781ULL),
        /*   22 */ static_cast<std::int64_t>(0x78E4'8040'5D7B'9658ULL), static_cast<std::int64_t>(0x54C9'31A2'C4B7'58CFULL),
        /*   23 */ static_cast<std::int64_t>(0x60B6'CD00'4AC9'4513ULL), static_cast<std::int64_t>(0x5D6D'C14F'03C5'E0A5ULL),
        /*   24 */ static_cast<std::int64_t>(0x4D5F'0A66'A23A'9DA9ULL), static_cast<std::int64_t>(0x3124'9AA5'9C9E'4D51ULL),
        /*   25 */ static_cast<std::int64_t>(0x7BCB'43D7'69F7'62A8ULL), static_cast<std::int64_t>(0x4EA0'F76F'60FD'4882ULL),
        /*   26 */ static_cast<std::int64_t>(0x6309'0312'BB2C'4EEDULL), static_cast<std::int64_t>(0x254D'92BF'80CA'A068ULL),
        /*   27 */ static_cast<std::int64_t>(0x4F3A'68DB'C8F0'3F24ULL), static_cast<std::int64_t>(0x1DD7'A899'33D5'4D20ULL),
        /*   28 */ static_cast<std::int64_t>(0x7EC3'DAF9'4180'6506ULL), static_cast<std::int64_t>(0x62F2'A75B'8622'1500ULL),
        /*   29 */ static_cast<std::int64_t>(0x6569'7BFA'9ACD'1D9FULL), static_cast<std::int64_t>(0x025B'B916'04E8'10CDULL),
        /*   30 */ static_cast<std::int64_t>(0x5121'2FFB'AF0A'7E18ULL), static_cast<std::int64_t>(0x6849'60DE'6A53'40A4ULL),
        /*   31 */ static_cast<std::int64_t>(0x40E7'5996'25A1'FE7AULL), static_cast<std::int64_t>(0x203A'B3E5'21DC'33B6ULL),
        /*   32 */ static_cast<std::int64_t>(0x67D8'8F56'A29C'CA5DULL), static_cast<std::int64_t>(0x19F7'863B'6960'52BDULL),
        /*   33 */ static_cast<std::int64_t>(0x5313'A5DE'E87D'6EB0ULL), static_cast<std::int64_t>(0x7B2C'6B62'BAB3'7564ULL),
        /*   34 */ static_cast<std::int64_t>(0x4276'1E4B'ED31'255AULL), static_cast<std::int64_t>(0x2F56'BC4E'FBC2'C450ULL),
        /*   35 */ static_cast<std::int64_t>(0x6A56'96DF'E1E8'3BC3ULL), static_cast<std::int64_t>(0x6557'93B1'92D1'3A1AULL),
        /*   36 */ static_cast<std::int64_t>(0x5512'124C'B4B9'C969ULL), static_cast<std::int64_t>(0x3779'42F4'7574'2E7BULL),
        /*   37 */ static_cast<std::int64_t>(0x440E'750A'2A2E'3ABAULL), static_cast<std::int64_t>(0x5F94'3590'5DF6'8B96ULL),
        /*   38 */ static_cast<std::int64_t>(0x6CE3'EE76'A9E3'912AULL), static_cast<std::int64_t>(0x65B9'EF4D'6324'1289ULL),
        /*   39 */ static_cast<std::int64_t>(0x571C'BEC5'54B6'0DBBULL), static_cast<std::int64_t>(0x6AFB'25D7'8283'4207ULL),
        /*   40 */ static_cast<std::int64_t>(0x45B0'989D'DD5E'7163ULL), static_cast<std::int64_t>(0x08C8'EB12'CECF'6806ULL),
        /*   41 */ static_cast<std::int64_t>(0x6F80'F42F'C897'1BD1ULL), static_cast<std::int64_t>(0x5ADB'11B7'B14B'D9A3ULL),
        /*   42 */ static_cast<std::int64_t>(0x5933'F68C'A078'E30EULL), static_cast<std::int64_t>(0x157C'0E2C'8DD6'47B5ULL),
        /*   43 */ static_cast<std::int64_t>(0x475C'C53D'4D2D'8271ULL), static_cast<std::int64_t>(0x5DFC'D823'A4AB'6C91ULL),
        /*   44 */ static_cast<std::int64_t>(0x722E'0862'1515'9D82ULL), static_cast<std::int64_t>(0x632E'269F'6DDF'141BULL),
        /*   45 */ static_cast<std::int64_t>(0x5B58'06B4'DDAA'E468ULL), static_cast<std::int64_t>(0x4F58'1EE5'F17F'4349ULL),
        /*   46 */ static_cast<std::int64_t>(0x4913'3890'B155'8386ULL), static_cast<std::int64_t>(0x72AC'E584'C132'9C3BULL),
        /*   47 */ static_cast<std::int64_t>(0x74EB'8DB4'4EEF'38D7ULL), static_cast<std::int64_t>(0x6AAE'3C07'9B84'2D2AULL),
        /*   48 */ static_cast<std::int64_t>(0x5D89'3E29'D8BF'60ACULL), static_cast<std::int64_t>(0x5558'3006'1603'5755ULL),
        /*   49 */ static_cast<std::int64_t>(0x4AD4'31BB'13CC'4D56ULL), static_cast<std::int64_t>(0x7779'C004'DE69'12ABULL),
        /*   50 */ static_cast<std::int64_t>(0x77B9'E92B'52E0'7BBEULL), static_cast<std::int64_t>(0x258F'99A1'63DB'5111ULL),
        /*   51 */ static_cast<std::int64_t>(0x5FC7'EDBC'424D'2FCBULL), static_cast<std::int64_t>(0x37A6'1481'1CAF'740DULL),
        /*   52 */ static_cast<std::int64_t>(0x4C9F'F163'683D'BFD5ULL), static_cast<std::int64_t>(0x7951'AA00'E3BF'900BULL),
        /*   53 */ static_cast<std::int64_t>(0x7A99'8238'A6C9'32EFULL), static_cast<std::int64_t>(0x754F'7667'D2CC'19ABULL),
        /*   54 */ static_cast<std::int64_t>(0x6214'682D'523A'8F26ULL), static_cast<std::int64_t>(0x2AA5'F853'0F09'AE22ULL),
        /*   55 */ static_cast<std::int64_t>(0x4E76'B9BD'DB62'0C1EULL), static_cast<std::int64_t>(0x5551'9375'A5A1'581BULL),
        /*   56 */ static_cast<std::int64_t>(0x7D8A'C2C9'5F03'4697ULL), static_cast<std::int64_t>(0x3BB5'B8BC'3C35'59C5ULL),
        /*   57 */ static_cast<std::int64_t>(0x646F'023A'B269'0545ULL), static_cast<std::int64_t>(0x7C91'6096'9691'149EULL),
        /*   58 */ static_cast<std::int64_t>(0x5058'CE95'5B87'376BULL), static_cast<std::int64_t>(0x16DA'B3AB'ABA7'43B2ULL),
        /*   59 */ static_cast<std::int64_t>(0x4047'0BAA'AF9F'5F88ULL), static_cast<std::int64_t>(0x78AE'F622'EFB9'02F5ULL),
        /*   60 */ static_cast<std::int64_t>(0x66D8'12AA'B298'98DBULL), static_cast<std::int64_t>(0x0DE4'BD04'B2C1'9E54ULL),
        /*   61 */ static_cast<std::int64_t>(0x5246'7555'5BAD'4715ULL), static_cast<std::int64_t>(0x57EA'30D0'8F01'4B76ULL),
        /*   62 */ static_cast<std::int64_t>(0x41D1'F777'7C8A'9F44ULL), static_cast<std::int64_t>(0x4654'F3DA'0C01'092CULL),
        /*   63 */ static_cast<std::int64_t>(0x694F'F258'C744'3207ULL), static_cast<std::int64_t>(0x23BB'1FC3'4668'0EACULL),
        /*   64 */ static_cast<std::int64_t>(0x543F'F513'D29C'F4D2ULL), static_cast<std::int64_t>(0x4FC8'E635'D1EC'D88AULL),
        /*   65 */ static_cast<std::int64_t>(0x4366'5DA9'754A'5D75ULL), static_cast<std::int64_t>(0x263A'51C4'A7F0'AD3BULL),
        /*   66 */ static_cast<std::int64_t>(0x6BD6'FC42'5543'C8BBULL), static_cast<std::int64_t>(0x56C3'B607'731A'AEC4ULL),
        /*   67 */ static_cast<std::int64_t>(0x5645'969B'7769'6D62ULL), static_cast<std::int64_t>(0x789C'919F'8F48'8BD0ULL),
        /*   68 */ static_cast<std::int64_t>(0x4504'787C'5F87'8AB5ULL), static_cast<std::int64_t>(0x46E3'A7B2'D906'D640ULL),
        /*   69 */ static_cast<std::int64_t>(0x6E6D'8D93'CC0C'1122ULL), static_cast<std::int64_t>(0x3E39'0C51'5B3E'239AULL),
        /*   70 */ static_cast<std::int64_t>(0x5857'A476'3CD6'741BULL), static_cast<std::int64_t>(0x4B60'D6A7'7C31'B615ULL),
        /*   71 */ static_cast<std::int64_t>(0x46AC'8391'CA45'29AFULL), static_cast<std::int64_t>(0x55E7'121F'968E'2B44ULL),
        /*   72 */ static_cast<std::int64_t>(0x7114'05B6'106E'A919ULL), static_cast<std::int64_t>(0x0971'B698'F0E3'786DULL),
        /*   73 */ static_cast<std::int64_t>(0x5A76'6AF8'0D25'5414ULL), static_cast<std::int64_t>(0x078E'2BAD'8D82'C6BDULL),
        /*   74 */ static_cast<std::int64_t>(0x485E'BBF9'A41D'DCDEULL), static_cast<std::int64_t>(0x6C71'BC8A'D79B'D231ULL),
        /*   75 */ static_cast<std::int64_t>(0x73CA'C65C'39C9'6161ULL), static_cast<std::int64_t>(0x2D82'C744'8C2C'8382ULL),
        /*   76 */ static_cast<std::int64_t>(0x5CA2'3849'C7D4'4DE7ULL), static_cast<std::int64_t>(0x3E02'3903'A356'CF9BULL),
        /*   77 */ static_cast<std::int64_t>(0x4A1B'603B'0643'7185ULL), static_cast<std::int64_t>(0x7E68'2D9C'82AB'D949ULL),
        /*   78 */ static_cast<std::int64_t>(0x7692'3391'A39F'1C09ULL), static_cast<std::int64_t>(0x4A40'48FA'6AAC'8EDBULL),
        /*   79 */ static_cast<std::int64_t>(0x5EDB'5C74'82E5'B007ULL), static_cast<std::int64_t>(0x5500'3A61'EEF0'7249ULL),
        /*   80 */ static_cast<std::int64_t>(0x4BE2'B05D'3584'8CD2ULL), static_cast<std::int64_t>(0x7733'61E7'F259'F507ULL),
        /*   81 */ static_cast<std::int64_t>(0x796A'B3C8'55A0'E151ULL), static_cast<std::int64_t>(0x3EB8'9CA6'508F'EE71ULL),
        /*   82 */ static_cast<std::int64_t>(0x6122'296D'114D'810DULL), static_cast<std::int64_t>(0x7EFA'16EB'73A6'585BULL),
        /*   83 */ static_cast<std::int64_t>(0x4DB4'EDF0'DAA4'673EULL), static_cast<std::int64_t>(0x3261'ABEF'8FB8'46AFULL),
        /*   84 */ static_cast<std::int64_t>(0x7C54'AFE7'C43A'3ECAULL), static_cast<std::int64_t>(0x1D69'1318'E5F3'A44BULL),
        /*   85 */ static_cast<std::int64_t>(0x6376'F31F'D02E'98A1ULL), static_cast<std::int64_t>(0x6454'0F47'1E5C'836FULL),
        /*   86 */ static_cast<std::int64_t>(0x4F92'5C19'7358'7A1BULL), static_cast<std::int64_t>(0x0376'729F'4B7D'35F3ULL),
        /*   87 */ static_cast<std::int64_t>(0x7F50'935B'EBC0'C35EULL), static_cast<std::int64_t>(0x38BD'8432'1261'EFEBULL),
        /*   88 */ static_cast<std::int64_t>(0x65DA'0F7C'BC9A'35E5ULL), static_cast<std::int64_t>(0x13CA'D028'0EB4'BFEFULL),
        /*   89 */ static_cast<std::int64_t>(0x517B'3F96'FD48'2B1DULL), static_cast<std::int64_t>(0x5CA2'4020'0BC3'CCBFULL),
        /*   90 */ static_cast<std::int64_t>(0x412F'6612'6439'BC17ULL), static_cast<std::int64_t>(0x63B5'0019'A303'0A33ULL),
        /*   91 */ static_cast<std::int64_t>(0x684B'D683'D38F'9359ULL), static_cast<std::int64_t>(0x1F88'0029'04D1'A9EAULL),
        /*   92 */ static_cast<std::int64_t>(0x536F'DECF'DC72'DC47ULL), static_cast<std::int64_t>(0x32D3'3354'03DA'EE55ULL),
        /*   93 */ static_cast<std::int64_t>(0x42BF'E573'16C2'49D2ULL), static_cast<std::int64_t>(0x5BDC'2910'0315'8B77ULL),
        /*   94 */ static_cast<std::int64_t>(0x6ACC'A251'BE03'A951ULL), static_cast<std::int64_t>(0x12F9'DB4C'D1BC'1258ULL),
        /*   95 */ static_cast<std::int64_t>(0x5570'81DA'FE69'5440ULL), static_cast<std::int64_t>(0x7594'AF70'A7C9'A847ULL),
        /*   96 */ static_cast<std::int64_t>(0x445A'017B'FEBA'A9CDULL), static_cast<std::int64_t>(0x4476'F2C0'863A'ED06ULL),
        /*   97 */ static_cast<std::int64_t>(0x6D5C'CF2C'CAC4'42E2ULL), static_cast<std::int64_t>(0x3A57'EACD'A391'7B3CULL),
        /*   98 */ static_cast<std::int64_t>(0x577D'728A'3BD0'3581ULL), static_cast<std::int64_t>(0x7B79'88A4'82DA'C8FDULL),
        /*   99 */ static_cast<std::int64_t>(0x45FD'F53B'630C'F79BULL), static_cast<std::int64_t>(0x15FA'D3B6'CF15'6D97ULL),
        /*  100 */ static_cast<std::int64_t>(0x6FFC'BB92'3814'BF5EULL), static_cast<std::int64_t>(0x565E'1F8A'E4EF'15BEULL),
        /*  101 */ static_cast<std::int64_t>(0x5996'FC74'F9AA'32B2ULL), static_cast<std::int64_t>(0x11E4'E608'B725'AAFFULL),
        /*  102 */ static_cast<std::int64_t>(0x47AB'FD2A'6154'F55BULL), static_cast<std::int64_t>(0x27EA'51A0'9284'88CCULL),
        /*  103 */ static_cast<std::int64_t>(0x72AC'C843'CEEE'555EULL), static_cast<std::int64_t>(0x7310'829A'8407'4146ULL),
        /*  104 */ static_cast<std::int64_t>(0x5BBD'6D03'0BF1'DDE5ULL), static_cast<std::int64_t>(0x4273'9BAE'D005'CDD2ULL),
        /*  105 */ static_cast<std::int64_t>(0x4964'5735'A327'E4B7ULL), static_cast<std::int64_t>(0x4EC2'E2F2'4004'A4A8ULL),
        /*  106 */ static_cast<std::int64_t>(0x756D'5855'D1D9'6DF2ULL), static_cast<std::int64_t>(0x4AD1'6B1D'333A'A10CULL),
        /*  107 */ static_cast<std::int64_t>(0x5DF1'1377'DB14'57F5ULL), static_cast<std::int64_t>(0x2241'227D'C295'4DA3ULL),
        /*  108 */ static_cast<std::int64_t>(0x4B27'42C6'48DD'132AULL), static_cast<std::int64_t>(0x4E9A'81FE'3544'3E1CULL),
        /*  109 */ static_cast<std::int64_t>(0x783E'D13D'4161'B844ULL), static_cast<std::int64_t>(0x175D'9CC9'EED3'9694ULL),
        /*  110 */ static_cast<std::int64_t>(0x6032'40FD'CDE7'C69CULL), static_cast<std::int64_t>(0x7917'B0A1'8BDC'7876ULL),
        /*  111 */ static_cast<std::int64_t>(0x4CF5'00CB'0B1F'D217ULL), static_cast<std::int64_t>(0x1412'F3B4'6FE3'9392ULL),
        /*  112 */ static_cast<std::int64_t>(0x7B21'9ADE'7832'E9BEULL), static_cast<std::int64_t>(0x5351'85ED'7FD2'85B6ULL),
        /*  113 */ static_cast<std::int64_t>(0x6281'48B1'F9C2'5498ULL), static_cast<std::int64_t>(0x42A7'9E57'9975'37C5ULL),
        /*  114 */ static_cast<std::int64_t>(0x4ECD'D3C1'949B'76E0ULL), static_cast<std::int64_t>(0x3552'E512'E12A'9304ULL),
        /*  115 */ static_cast<std::int64_t>(0x7E16'1F9C'20F8'BE33ULL), static_cast<std::int64_t>(0x6EEB'081E'3510'EB39ULL),
        /*  116 */ static_cast<std::int64_t>(0x64DE'7FB0'1A60'9829ULL), static_cast<std::int64_t>(0x3F22'6CE4'F740'BC2EULL),
        /*  117 */ static_cast<std::int64_t>(0x50B1'FFC0'151A'1354ULL), static_cast<std::int64_t>(0x3281'F0B7'2C33'C9BEULL),
        /*  118 */ static_cast<std::int64_t>(0x408E'6633'4414'DC43ULL), static_cast<std::int64_t>(0x4201'8D5F'568F'D498ULL),
        /*  119 */ static_cast<std::int64_t>(0x674A'3D1E'D354'939FULL), static_cast<std::int64_t>(0x1CCF'4898'8A7F'BA8DULL),
        /*  120 */ static_cast<std::int64_t>(0x52A1'CA7F'0F76'DC7FULL), static_cast<std::int64_t>(0x30A5'D3AD'3B99'620BULL),
        /*  121 */ static_cast<std::int64_t>(0x421B'0865'A5F8'B065ULL), static_cast<std::int64_t>(0x73B7'DC8A'9614'4E6FULL),
        /*  122 */ static_cast<std::int64_t>(0x69C4'DA3C'3CC1'1A3CULL), static_cast<std::int64_t>(0x52BF'C744'2353'B0B1ULL),
        /*  123 */ static_cast<std::int64_t>(0x549D'7B63'63CD'AE96ULL), static_cast<std::int64_t>(0x7566'3903'4F76'26F4ULL),
        /*  124 */ static_cast<std::int64_t>(0x43B1'2F82'B63E'2545ULL), static_cast<std::int64_t>(0x4451'C735'D92B'525DULL),
        /*  125 */ static_cast<std::int64_t>(0x6C4E'B26A'BD30'3BA2ULL), static_cast<std::int64_t>(0x3A1C'71EF'C1DE'EA2EULL),
        /*  126 */ static_cast<std::int64_t>(0x56A5'5B88'9759'C94EULL), static_cast<std::int64_t>(0x61B0'5B26'34B2'54F2ULL),
        /*  127 */ static_cast<std::int64_t>(0x4551'1606'DF7B'0772ULL), static_cast<std::int64_t>(0x1AF3'7C1E'908E'AA5BULL),
        /*  128 */ static_cast<std::int64_t>(0x6EE8'233E'325E'7250ULL), static_cast<std::int64_t>(0x2B1F'2CFD'B417'76F8ULL),
        /*  129 */ static_cast<std::int64_t>(0x58B9'B5CB'5B7E'C1D9ULL), static_cast<std::int64_t>(0x6F4C'23FE'29AC'5F2DULL),
        /*  130 */ static_cast<std::int64_t>(0x46FA'F7D5'E2CB'CE47ULL), static_cast<std::int64_t>(0x72A3'4FFE'87BD'18F1ULL),
        /*  131 */ static_cast<std::int64_t>(0x7191'8C89'6ADF'B073ULL), static_cast<std::int64_t>(0x0438'7FFD'A5FB'5B1BULL),
        /*  132 */ static_cast<std::int64_t>(0x5ADA'D6D4'557F'C05CULL), static_cast<std::int64_t>(0x0360'6664'84C9'15AFULL),
        /*  133 */ static_cast<std::int64_t>(0x48AF'1243'7799'66B0ULL), static_cast<std::int64_t>(0x02B3'851D'3707'448CULL),
        /*  134 */ static_cast<std::int64_t>(0x744B'506B'F28F'0AB3ULL), static_cast<std::int64_t>(0x1DEC'082E'BE72'0746ULL),
        /*  135 */ static_cast<std::int64_t>(0x5D09'0D23'2872'6EF5ULL), static_cast<std::int64_t>(0x64BC'D358'985B'3905ULL),
        /*  136 */ static_cast<std::int64_t>(0x4A6D'A41C'205B'8BF7ULL), static_cast<std::int64_t>(0x6A30'A913'AD15'C738ULL),
        /*  137 */ static_cast<std::int64_t>(0x7715'D360'33C5'ACBFULL), static_cast<std::int64_t>(0x5D1A'A81F'7B56'0B8CULL),
        /*  138 */ static_cast<std::int64_t>(0x5F44'A919'C304'8A32ULL), static_cast<std::int64_t>(0x7DAE'ECE5'FC44'D609ULL),
        /*  139 */ static_cast<std::int64_t>(0x4C36'EDAE'359D'3B5BULL), static_cast<std::int64_t>(0x7E25'8A51'969D'7808ULL),
        /*  140 */ static_cast<std::int64_t>(0x79F1'7C49'EF61'F893ULL), static_cast<std::int64_t>(0x16A2'76E8'F0FB'F33FULL),
        /*  141 */ static_cast<std::int64_t>(0x618D'FD07'F2B4'C6DCULL), static_cast<std::int64_t>(0x121B'9253'F3FC'C299ULL),
        /*  142 */ static_cast<std::int64_t>(0x4E0B'30D3'2890'9F16ULL), static_cast<std::int64_t>(0x41AF'A843'2997'0214ULL),
        /*  143 */ static_cast<std::int64_t>(0x7CDE'B485'0DB4'31BDULL), static_cast<std::int64_t>(0x4F7F'739E'A8F1'9CEDULL),
        /*  144 */ static_cast<std::int64_t>(0x63E5'5D37'3E29'C164ULL), static_cast<std::int64_t>(0x3F99'294B'BA5A'E3F1ULL),
        /*  145 */ static_cast<std::int64_t>(0x4FEA'B0F8'FE87'CDE9ULL), static_cast<std::int64_t>(0x7FAD'BAA2'FB7B'E98DULL),
        /*  146 */ static_cast<std::int64_t>(0x7FDD'E7F4'CA72'E30FULL), static_cast<std::int64_t>(0x7F7C'5DD1'925F'DC15ULL),
        /*  147 */ static_cast<std::int64_t>(0x664B'1FF7'085B'E8D9ULL), static_cast<std::int64_t>(0x4C63'7E41'41E6'49ABULL),
        /*  148 */ static_cast<std::int64_t>(0x51D5'B32C'06AF'ED7AULL), static_cast<std::int64_t>(0x704F'9834'34B8'3AEFULL),
        /*  149 */ static_cast<std::int64_t>(0x4177'C289'9EF3'2462ULL), static_cast<std::int64_t>(0x26A6'135C'F6F9'C8BFULL),
        /*  150 */ static_cast<std::int64_t>(0x68BF'9DA8'FE51'D3D0ULL), static_cast<std::int64_t>(0x3DD6'8561'8B29'4132ULL),
        /*  151 */ static_cast<std::int64_t>(0x53CC'7E20'CB74'A973ULL), static_cast<std::int64_t>(0x4B12'044E'08ED'CDC2ULL),
        /*  152 */ static_cast<std::int64_t>(0x4309'FE80'A2C3'BAC2ULL), static_cast<std::int64_t>(0x6F41'9D0B'3A57'D7CEULL),
        /*  153 */ static_cast<std::int64_t>(0x6B43'30CD'D139'2AD1ULL), static_cast<std::int64_t>(0x3202'94DE'C3BF'BFB0ULL),
        /*  154 */ static_cast<std::int64_t>(0x55CF'5A3E'40FA'88A7ULL), static_cast<std::int64_t>(0x419B'AA4B'CFCC'995AULL),
        /*  155 */ static_cast<std::int64_t>(0x44A5'E1CB'672E'D3B9ULL), static_cast<std::int64_t>(0x1AE2'EEA3'0CA3'ADE1ULL),
        /*  156 */ static_cast<std::int64_t>(0x6DD6'3612'3EB1'52C1ULL), static_cast<std::int64_t>(0x77D1'7DD1'ADD2'AFCFULL),
        /*  157 */ static_cast<std::int64_t>(0x57DE'91A8'3227'7567ULL), static_cast<std::int64_t>(0x7974'64A7'BE42'263FULL),
        /*  158 */ static_cast<std::int64_t>(0x464B'A7B9'C1B9'2AB9ULL), static_cast<std::int64_t>(0x4790'5086'31CE'84FFULL),
        /*  159 */ static_cast<std::int64_t>(0x7079'0C5C'6928'445CULL), static_cast<std::int64_t>(0x0C1A'1A70'4FB0'D4CCULL),
        /*  160 */ static_cast<std::int64_t>(0x59FA'7049'EDB9'D049ULL), static_cast<std::int64_t>(0x567B'4859'D95A'43D6ULL),
        /*  161 */ static_cast<std::int64_t>(0x47FB'8D07'F161'736EULL), static_cast<std::int64_t>(0x11FC'39E1'7AAE'9CABULL),
        /*  162 */ static_cast<std::int64_t>(0x732C'14D9'8235'857DULL), static_cast<std::int64_t>(0x032D'2968'C44A'9445ULL),
        /*  163 */ static_cast<std::int64_t>(0x5C23'43E1'34F7'9DFDULL), static_cast<std::int64_t>(0x4F57'5453'D03B'A9D1ULL),
        /*  164 */ static_cast<std::int64_t>(0x49B5'CFE7'5D92'E4CAULL), static_cast<std::int64_t>(0x72AC'4376'402F'BB0EULL),
        /*  165 */ static_cast<std::int64_t>(0x75EF'B30B'C8EB'07ABULL), static_cast<std::int64_t>(0x0446'D256'CD19'2B49ULL),
        /*  166 */ static_cast<std::int64_t>(0x5E59'5C09'6D88'D2EFULL), static_cast<std::int64_t>(0x1D05'7512'3DAD'BC3AULL),
        /*  167 */ static_cast<std::int64_t>(0x4B7A'B007'8AD3'DBF2ULL), static_cast<std::int64_t>(0x4A6A'C40E'97BE'302FULL),
        /*  168 */ static_cast<std::int64_t>(0x78C4'4CD8'DE1F'C650ULL), static_cast<std::int64_t>(0x7711'39B0'F2C9'E6B1ULL),
        /*  169 */ static_cast<std::int64_t>(0x609D'0A47'1819'6B73ULL), static_cast<std::int64_t>(0x78DA'948D'8F07'EBC1ULL),
        /*  170 */ static_cast<std::int64_t>(0x4D4A'6E9F'467A'BC5CULL), static_cast<std::int64_t>(0x60AE'DD3E'0C06'5634ULL),
        /*  171 */ static_cast<std::int64_t>(0x7BAA'4A98'70C4'6094ULL), static_cast<std::int64_t>(0x344A'FB96'79A3'BD20ULL),
        /*  172 */ static_cast<std::int64_t>(0x62EE'A213'8D69'E6DDULL), static_cast<std::int64_t>(0x103B'FC78'614F'CA80ULL),
        /*  173 */ static_cast<std::int64_t>(0x4F25'4E76'0ABB'1F17ULL), static_cast<std::int64_t>(0x2696'6393'810C'A200ULL),
        /*  174 */ static_cast<std::int64_t>(0x7EA2'1723'445E'9825ULL), static_cast<std::int64_t>(0x2423'D285'9B47'6999ULL),
        /*  175 */ static_cast<std::int64_t>(0x654E'78E9'037E'E01DULL), static_cast<std::int64_t>(0x69B6'4204'7C39'2148ULL),
        /*  176 */ static_cast<std::int64_t>(0x510B'93ED'9C65'8017ULL), static_cast<std::int64_t>(0x6E2B'6803'9694'1AA0ULL),
        /*  177 */ static_cast<std::int64_t>(0x40D6'0FF1'49EA'CCDFULL), static_cast<std::int64_t>(0x71BC'5336'1210'154DULL),
        /*  178 */ static_cast<std::int64_t>(0x67BC'E64E'DCAA'E166ULL), static_cast<std::int64_t>(0x1C60'8523'5019'BBAEULL),
        /*  179 */ static_cast<std::int64_t>(0x52FD'850B'E3BB'E784ULL), static_cast<std::int64_t>(0x7D1A'041C'4014'9625ULL),
        /*  180 */ static_cast<std::int64_t>(0x4264'6A6F'E963'1F9DULL), static_cast<std::int64_t>(0x4A7B'367D'0010'781DULL),
        /*  181 */ static_cast<std::int64_t>(0x6A3A'43E6'4238'3295ULL), static_cast<std::int64_t>(0x5D91'F0C8'001A'59C8ULL),
        /*  182 */ static_cast<std::int64_t>(0x54FB'6985'01C6'8EDEULL), static_cast<std::int64_t>(0x17A7'F3D3'3348'47D4ULL),
        /*  183 */ static_cast<std::int64_t>(0x43FC'546A'67D2'0BE4ULL), static_cast<std::int64_t>(0x7953'2975'C2A0'3976ULL),
        /*  184 */ static_cast<std::int64_t>(0x6CC6'ED77'0C83'463BULL), static_cast<std::int64_t>(0x0EEB'7589'3766'C256ULL),
        /*  185 */ static_cast<std::int64_t>(0x5705'8AC5'A39C'382FULL), static_cast<std::int64_t>(0x2589'2AD4'2C52'3512ULL),
        /*  186 */ static_cast<std::int64_t>(0x459E'089E'1C7C'F9BFULL), static_cast<std::int64_t>(0x37A0'EF10'2374'F742ULL),
        /*  187 */ static_cast<std::int64_t>(0x6F63'40FC'FA61'8F98ULL), static_cast<std::int64_t>(0x5901'7E80'38BB'2536ULL),
        /*  188 */ static_cast<std::int64_t>(0x591C'33FD'951A'D946ULL), static_cast<std::int64_t>(0x7A67'9866'93C8'EA91ULL),
        /*  189 */ static_cast<std::int64_t>(0x4749'C331'4415'7A9FULL), static_cast<std::int64_t>(0x151F'AD1E'DCA0'BBA8ULL),
        /*  190 */ static_cast<std::int64_t>(0x720F'9EB5'39BB'F765ULL), static_cast<std::int64_t>(0x0832'AE97'C767'92A5ULL),
        /*  191 */ static_cast<std::int64_t>(0x5B3F'B22A'9496'5F84ULL), static_cast<std::int64_t>(0x068E'F213'05EC'7551ULL),
        /*  192 */ static_cast<std::int64_t>(0x48FF'C1BB'AA11'E603ULL), static_cast<std::int64_t>(0x1ED8'C1A8'D189'F774ULL),
        /*  193 */ static_cast<std::int64_t>(0x74CC'692C'434F'D66BULL), static_cast<std::int64_t>(0x4AF4'690E'1C0F'F253ULL),
        /*  194 */ static_cast<std::int64_t>(0x5D70'5423'690C'AB89ULL), static_cast<std::int64_t>(0x225D'20D8'1673'2843ULL),
        /*  195 */ static_cast<std::int64_t>(0x4AC0'434F'873D'5607ULL), static_cast<std::int64_t>(0x3517'4D79'AB8F'5369ULL),
        /*  196 */ static_cast<std::int64_t>(0x779A'054C'0B95'5672ULL), static_cast<std::int64_t>(0x21BE'E25C'45B2'1F0EULL),
        /*  197 */ static_cast<std::int64_t>(0x5FAE'6AA3'3C77'785BULL), static_cast<std::int64_t>(0x3498'B516'9E28'18D8ULL),
        /*  198 */ static_cast<std::int64_t>(0x4C8B'8882'96C5'F9E2ULL), static_cast<std::int64_t>(0x5D46'F745'4B53'4713ULL),
        /*  199 */ static_cast<std::int64_t>(0x7A78'DA6A'8AD6'5C9DULL), static_cast<std::int64_t>(0x7BA4'BED5'4552'0B52ULL),
        /*  200 */ static_cast<std::int64_t>(0x61FA'4855'3BDE'B07EULL), static_cast<std::int64_t>(0x2FB6'FF11'0441'A2A8ULL),
        /*  201 */ static_cast<std::int64_t>(0x4E61'D377'6318'8D31ULL), static_cast<std::int64_t>(0x72F8'CC0D'9D01'4EEDULL),
        /*  202 */ static_cast<std::int64_t>(0x7D69'5258'9E8D'AEB6ULL), static_cast<std::int64_t>(0x1E5A'E015'C802'17E1ULL),
        /*  203 */ static_cast<std::int64_t>(0x6454'41E0'7ED7'BEF8ULL), static_cast<std::int64_t>(0x1848'B344'A001'ACB4ULL),
        /*  204 */ static_cast<std::int64_t>(0x5043'67E6'CBDF'CBF9ULL), static_cast<std::int64_t>(0x603A'2903'B334'8A2AULL),
        /*  205 */ static_cast<std::int64_t>(0x4035'ECB8'A319'6FFBULL), static_cast<std::int64_t>(0x002E'8736'28F6'D4EEULL),
        /*  206 */ static_cast<std::int64_t>(0x66BC'ADF4'3828'B32BULL), static_cast<std::int64_t>(0x19E4'0B89'DB24'87E3ULL),
        /*  207 */ static_cast<std::int64_t>(0x5230'8B29'C686'F5BCULL), static_cast<std::int64_t>(0x14B6'6FA1'7C1D'3983ULL),
        /*  208 */ static_cast<std::int64_t>(0x41C0'6F54'9ED2'5E30ULL), static_cast<std::int64_t>(0x1091'F2E7'967D'C79CULL),
        /*  209 */ static_cast<std::int64_t>(0x6933'E554'3150'96B3ULL), static_cast<std::int64_t>(0x341C'B7D8'F0C9'3F5FULL),
        /*  210 */ static_cast<std::int64_t>(0x5429'8443'5AA6'DEF5ULL), static_cast<std::int64_t>(0x767D'5FE0'C0A0'FF80ULL),
        /*  211 */ static_cast<std::int64_t>(0x4354'69CF'7BB8'B25EULL), static_cast<std::int64_t>(0x2B97'7FE7'0080'CC66ULL),
        /*  212 */ static_cast<std::int64_t>(0x6BBA'42E5'92C1'1D63ULL), static_cast<std::int64_t>(0x5F58'CCA4'CD9A'E0A3ULL),
        /*  213 */ static_cast<std::int64_t>(0x562E'9BEA'DBCD'B11CULL), static_cast<std::int64_t>(0x4C47'0A1D'7148'B3B6ULL),
        /*  214 */ static_cast<std::int64_t>(0x44F2'1655'7CA4'8DB0ULL), static_cast<std::int64_t>(0x3D05'A1B1'276D'5C92ULL),
        /*  215 */ static_cast<std::int64_t>(0x6E50'23BB'FAA0'E2B3ULL), static_cast<std::int64_t>(0x7B3C'35E8'3F15'60E9ULL),
        /*  216 */ static_cast<std::int64_t>(0x5840'1C96'621A'4EF6ULL), static_cast<std::int64_t>(0x2F63'5E53'65AA'B3EDULL),
        /*  217 */ static_cast<std::int64_t>(0x4699'B078'4E7B'725EULL), static_cast<std::int64_t>(0x591C'4B75'EAEE'F658ULL),
        /*  218 */ static_cast<std::int64_t>(0x70F5'E726'E3F8'B6FDULL), static_cast<std::int64_t>(0x74FA'1256'44B1'8A26ULL),
        /*  219 */ static_cast<std::int64_t>(0x5A5E'5285'832D'5F31ULL), static_cast<std::int64_t>(0x43FB'41DE'9D5A'D4EBULL),
        /*  220 */ static_cast<std::int64_t>(0x484B'7537'9C24'4C27ULL), static_cast<std::int64_t>(0x4FFC'34B2'177B'DD89ULL),
        /*  221 */ static_cast<std::int64_t>(0x73AB'EEBF'603A'1372ULL), static_cast<std::int64_t>(0x4CC6'BAB6'8BF9'6274ULL),
        /*  222 */ static_cast<std::int64_t>(0x5C89'8BCC'4CFB'42C2ULL), static_cast<std::int64_t>(0x0A38'955E'D661'1B90ULL),
        /*  223 */ static_cast<std::int64_t>(0x4A07'A309'D72F'689BULL), static_cast<std::int64_t>(0x21C6'DDE5'784D'AFA7ULL),
        /*  224 */ static_cast<std::int64_t>(0x7672'9E76'2518'A75EULL), static_cast<std::int64_t>(0x693E'2FD5'8D49'190BULL),
        /*  225 */ static_cast<std::int64_t>(0x5EC2'185E'8413'B918ULL), static_cast<std::int64_t>(0x5431'BFDE'0AA0'E0D5ULL),
        /*  226 */ static_cast<std::int64_t>(0x4BCE'79E5'3676'2DADULL), static_cast<std::int64_t>(0x29C1'664B'3BB3'E711ULL),
        /*  227 */ static_cast<std::int64_t>(0x794A'5CA1'F0BD'15E2ULL), static_cast<std::int64_t>(0x0F9B'D6DE'C5EC'A4E8ULL),
        /*  228 */ static_cast<std::int64_t>(0x6108'4A1B'26FD'AB1BULL), static_cast<std::int64_t>(0x2616'457F'04BD'50BAULL),
        /*  229 */ static_cast<std::int64_t>(0x4DA0'3B48'EBFE'227CULL), static_cast<std::int64_t>(0x1E78'3798'D097'73C8ULL),
        /*  230 */ static_cast<std::int64_t>(0x7C33'920E'4663'6A60ULL), static_cast<std::int64_t>(0x30C0'58F4'80F2'52D9ULL),
        /*  231 */ static_cast<std::int64_t>(0x635C'74D8'384F'884DULL), static_cast<std::int64_t>(0x0D66'AD90'6728'4247ULL),
        /*  232 */ static_cast<std::int64_t>(0x4F7D'2A46'9372'D370ULL), static_cast<std::int64_t>(0x711E'F140'5286'9B6CULL),
        /*  233 */ static_cast<std::int64_t>(0x7F2E'AA0A'8584'8581ULL), static_cast<std::int64_t>(0x34FE'4ECD'50D7'5F14ULL),
        /*  234 */ static_cast<std::int64_t>(0x65BE'EE6E'D136'D134ULL), static_cast<std::int64_t>(0x2A65'0BD7'73DF'7F43ULL),
        /*  235 */ static_cast<std::int64_t>(0x5165'8B8B'DA92'40F6ULL), static_cast<std::int64_t>(0x551D'A312'C319'329CULL),
        /*  236 */ static_cast<std::int64_t>(0x411E'093C'AEDB'672BULL), static_cast<std::int64_t>(0x5DB1'4F42'35AD'C217ULL),
        /*  237 */ static_cast<std::int64_t>(0x6830'0EC7'7E2B'D845ULL), static_cast<std::int64_t>(0x7C4E'E536'BC49'368AULL),
        /*  238 */ static_cast<std::int64_t>(0x5359'A56C'64EF'E037ULL), static_cast<std::int64_t>(0x7D0B'EA92'303A'9208ULL),
        /*  239 */ static_cast<std::int64_t>(0x42AE'1DF0'50BF'E693ULL), static_cast<std::int64_t>(0x173C'BBA8'2695'41A0ULL),
        /*  240 */ static_cast<std::int64_t>(0x6AB0'2FE6'E799'70EBULL), static_cast<std::int64_t>(0x3EC7'92A6'A422'029AULL),
        /*  241 */ static_cast<std::int64_t>(0x5559'BFEB'EC7A'C0BCULL), static_cast<std::int64_t>(0x3239'421E'E9B4'CEE1ULL),
        /*  242 */ static_cast<std::int64_t>(0x4447'CCBC'BD2F'0096ULL), static_cast<std::int64_t>(0x5B61'01B2'5490'A581ULL),
        /*  243 */ static_cast<std::int64_t>(0x6D3F'ADFA'C84B'3424ULL), static_cast<std::int64_t>(0x2BCE'691D'541A'A268ULL),
        /*  244 */ static_cast<std::int64_t>(0x5766'24C8'A03C'29B6ULL), static_cast<std::int64_t>(0x563E'BA7D'DCE2'1B87ULL),
        /*  245 */ static_cast<std::int64_t>(0x45EB'50A0'8030'215EULL), static_cast<std::int64_t>(0x7832'2ECB'171B'4939ULL),
        /*  246 */ static_cast<std::int64_t>(0x6FDE'E767'3380'3564ULL), static_cast<std::int64_t>(0x59E9'E478'24F8'7527ULL),
        /*  247 */ static_cast<std::int64_t>(0x597F'1F85'C2CC'F783ULL), static_cast<std::int64_t>(0x6187'E9F9'B72D'2A86ULL),
        /*  248 */ static_cast<std::int64_t>(0x4798'E604'9BD7'2C69ULL), static_cast<std::int64_t>(0x346C'BB2E'2C24'2205ULL),
        /*  249 */ static_cast<std::int64_t>(0x728E'3CD4'2C8B'7A42ULL), static_cast<std::int64_t>(0x20AD'F849'E039'D007ULL),
        /*  250 */ static_cast<std::int64_t>(0x5BA4'FD76'8A09'2E9BULL), static_cast<std::int64_t>(0x33BE'603B'19C7'D99FULL),
        /*  251 */ static_cast<std::int64_t>(0x4950'CAC5'3B3A'8BAFULL), static_cast<std::int64_t>(0x42FE'B362'7B06'47B3ULL),
        /*  252 */ static_cast<std::int64_t>(0x754E'113B'91F7'45E5ULL), static_cast<std::int64_t>(0x5197'856A'5E70'72B8ULL),
        /*  253 */ static_cast<std::int64_t>(0x5DD8'0DC9'4192'9E51ULL), static_cast<std::int64_t>(0x27AC'6ABB'7EC0'5BC6ULL),
        /*  254 */ static_cast<std::int64_t>(0x4B13'3E3A'9ADB'B1DAULL), static_cast<std::int64_t>(0x52F0'5562'CBCD'1638ULL),
        /*  255 */ static_cast<std::int64_t>(0x781E'C9F7'5E2C'4FC4ULL), static_cast<std::int64_t>(0x1E4D'556A'DFAE'89F3ULL),
        /*  256 */ static_cast<std::int64_t>(0x6018'A192'B1BD'0C9CULL), static_cast<std::int64_t>(0x7EA4'4455'7FBE'D4C3ULL),
        /*  257 */ static_cast<std::int64_t>(0x4CE0'8142'27CA'707DULL), static_cast<std::int64_t>(0x4BB6'9D11'32FF'109CULL),
        /*  258 */ static_cast<std::int64_t>(0x7B00'CED0'3FAA'4D95ULL), static_cast<std::int64_t>(0x5F8A'94E8'5198'1A93ULL),
        /*  259 */ static_cast<std::int64_t>(0x6267'0BD9'CC88'3E11ULL), static_cast<std::int64_t>(0x32D5'43ED'0E13'4875ULL),
        /*  260 */ static_cast<std::int64_t>(0x4EB8'D647'D6D3'64DAULL), static_cast<std::int64_t>(0x5BDD'CFF0'D80F'6D2BULL),
        /*  261 */ static_cast<std::int64_t>(0x7DF4'8A0C'8AEB'D491ULL), static_cast<std::int64_t>(0x12FC'7FE7'C018'AEABULL),
        /*  262 */ static_cast<std::int64_t>(0x64C3'A1A3'A256'43A7ULL), static_cast<std::int64_t>(0x28C9'FFEC'99AD'5889ULL),
        /*  263 */ static_cast<std::int64_t>(0x509C'814F'B511'CFB9ULL), static_cast<std::int64_t>(0x0707'FFF0'7AF1'13A1ULL),
        /*  264 */ static_cast<std::int64_t>(0x407D'343F'C40E'3FC7ULL), static_cast<std::int64_t>(0x1F39'998D'2F27'42E7ULL),
        /*  265 */ static_cast<std::int64_t>(0x672E'B9FF'A016'CC71ULL), static_cast<std::int64_t>(0x7EC2'8F48'4B72'04A4ULL),
        /*  266 */ static_cast<std::int64_t>(0x528B'C7FF'B345'705BULL), static_cast<std::int64_t>(0x189B'A5D3'6F8E'6A1DULL),
        /*  267 */ static_cast<std::int64_t>(0x4209'6CCC'8F6A'C048ULL), static_cast<std::int64_t>(0x7A16'1E42'BFA5'21B1ULL),
        /*  268 */ static_cast<std::int64_t>(0x69A8'AE14'18AA'CD41ULL), static_cast<std::int64_t>(0x4356'96D1'32A1'CF81ULL),
        /*  269 */ static_cast<std::int64_t>(0x5486'F1A9'AD55'7101ULL), static_cast<std::int64_t>(0x1C45'4574'2881'72CEULL),
        /*  270 */ static_cast<std::int64_t>(0x439F'27BA'F111'2734ULL), static_cast<std::int64_t>(0x169D'D129'BA01'28A5ULL),
        /*  271 */ static_cast<std::int64_t>(0x6C31'D92B'1B4E'A520ULL), static_cast<std::int64_t>(0x242F'B50F'9001'DAA1ULL),
        /*  272 */ static_cast<std::int64_t>(0x568E'4755'AF72'1DB3ULL), static_cast<std::int64_t>(0x368C'90D9'4001'7BB4ULL),
        /*  273 */ static_cast<std::int64_t>(0x453E'9F77'BF8E'7E29ULL), static_cast<std::int64_t>(0x120A'0D7A'999A'C95DULL),
        /*  274 */ static_cast<std::int64_t>(0x6ECA'98BF'98E3'FD0EULL), static_cast<std::int64_t>(0x5010'1590'F5C4'7561ULL),
        /*  275 */ static_cast<std::int64_t>(0x58A2'13CC'7A4F'FDA5ULL), static_cast<std::int64_t>(0x2673'4473'F7D0'5DE8ULL),
        /*  276 */ static_cast<std::int64_t>(0x46E8'0FD6'C83F'FE1DULL), static_cast<std::int64_t>(0x6B8F'69F6'5FD9'E4B9ULL),
        /*  277 */ static_cast<std::int64_t>(0x7173'4C8A'D9FF'FCFCULL), static_cast<std::int64_t>(0x45B2'4323'CC8F'D45CULL),
        /*  278 */ static_cast<std::int64_t>(0x5AC2'A3A2'47FF'FD96ULL), static_cast<std::int64_t>(0x6AF5'0283'0A0C'A9E3ULL),
        /*  279 */ static_cast<std::int64_t>(0x489B'B61B'6CCC'CADFULL), static_cast<std::int64_t>(0x08C4'0202'6E70'87E9ULL),
        /*  280 */ static_cast<std::int64_t>(0x742C'5692'47AE'1164ULL), static_cast<std::int64_t>(0x746C'D003'E3E7'3FDBULL),
        /*  281 */ static_cast<std::int64_t>(0x5CF0'4541'D2F1'A783ULL), static_cast<std::int64_t>(0x76BD'7336'4FEC'3315ULL),
        /*  282 */ static_cast<std::int64_t>(0x4A59'D101'758E'1F9CULL), static_cast<std::int64_t>(0x5EFD'F5C5'0CBC'F5ABULL),
        /*  283 */ static_cast<std::int64_t>(0x76F6'1B35'88E3'65C7ULL), static_cast<std::int64_t>(0x4B2F'EFA1'ADFB'22ABULL),
        /*  284 */ static_cast<std::int64_t>(0x5F2B'48F7'A0B5'EB06ULL), static_cast<std::int64_t>(0x08F3'261A'F195'B555ULL),
        /*  285 */ static_cast<std::int64_t>(0x4C22'A0C6'1A2B'226BULL), static_cast<std::int64_t>(0x20C2'84E2'5ADE'2AABULL),
        /*  286 */ static_cast<std::int64_t>(0x79D1'013C'F6AB'6A45ULL), static_cast<std::int64_t>(0x1AD0'D49D'5E30'4444ULL),
        /*  287 */ static_cast<std::int64_t>(0x6174'00FD'9222'BB6AULL), static_cast<std::int64_t>(0x48A7'107D'E4F3'69D0ULL),
        /*  288 */ static_cast<std::int64_t>(0x4DF6'6731'41B5'62BBULL), static_cast<std::int64_t>(0x53B8'D9FE'50C2'BB0DULL),
        /*  289 */ static_cast<std::int64_t>(0x7CBD'71E8'6922'3792ULL), static_cast<std::int64_t>(0x52C1'5CCA'1AD1'2B48ULL),
        /*  290 */ static_cast<std::int64_t>(0x63CA'C186'BA81'C60EULL), static_cast<std::int64_t>(0x7567'7D6E'7BDA'8906ULL),
        /*  291 */ static_cast<std::int64_t>(0x4FD5'679E'FB9B'04D8ULL), static_cast<std::int64_t>(0x5DEC'6458'6315'3A6CULL),
        /*  292 */ static_cast<std::int64_t>(0x7FBB'D8FE'5F5E'6E27ULL), static_cast<std::int64_t>(0x497A'3A27'04EE'C3DFULL),
    }};
};

class DoubleToDecimal final {
public:
    static constexpr int P = 53;
    static constexpr int W = (64 - 1) - (P - 1);
    static constexpr int Q_MIN = (-1 << (W - 1)) - P + 3;
    static constexpr int Q_MAX = (1 << (W - 1)) - P;

    static constexpr int E_MIN = -323;
    static constexpr int E_MAX = 309;

    static constexpr std::int64_t C_TINY = 3;

    static constexpr int K_MIN = -324;
    static constexpr int K_MAX = 292;

    static constexpr int H = 17;
    static constexpr int MAX_CHARS = H + 7;

    static std::string toString(double v) {
        return threadLocalInstance().toDecimalString(v);
    }

    static void appendTo(double v, std::string& out) {
        threadLocalInstance().appendDecimalTo(v, out);
    }

    static void appendTo(double v, std::ostream& os) {
        os << toString(v);
    }

private:
    static constexpr std::int64_t C_MIN = std::int64_t{1} << (P - 1);
    static constexpr int BQ_MASK = (1 << W) - 1;
    static constexpr std::int64_t T_MASK = (std::int64_t{1} << (P - 1)) - 1;
    static constexpr std::uint64_t MASK_63 = (std::uint64_t{1} << 63) - 1;
    static constexpr int MASK_28 = (1 << 28) - 1;

    static constexpr int NON_SPECIAL = 0;
    static constexpr int PLUS_ZERO = 1;
    static constexpr int MINUS_ZERO = 2;
    static constexpr int PLUS_INF = 3;
    static constexpr int MINUS_INF = 4;
    static constexpr int NAN_VAL = 5;

    char chars_[MAX_CHARS]{};
    int index_ = -1;

    DoubleToDecimal() = default;

    static DoubleToDecimal& threadLocalInstance() {
        static thread_local DoubleToDecimal instance;
        return instance;
    }

    std::string_view charsToView() const noexcept {
        return std::string_view(chars_, static_cast<std::size_t>(index_ + 1));
    }

    std::string toDecimalString(double v) {
        switch (toDecimal(v)) {
            case NON_SPECIAL: return std::string(charsToView());
            case PLUS_ZERO:   return "0.0";
            case MINUS_ZERO:  return "-0.0";
            case PLUS_INF:    return "Infinity";
            case MINUS_INF:   return "-Infinity";
            default:          return "NaN";
        }
    }

    void appendDecimalTo(double v, std::string& out) {
        switch (toDecimal(v)) {
            case NON_SPECIAL: out.append(charsToView()); break;
            case PLUS_ZERO:   out.append("0.0"); break;
            case MINUS_ZERO:  out.append("-0.0"); break;
            case PLUS_INF:    out.append("Infinity"); break;
            case MINUS_INF:   out.append("-Infinity"); break;
            default:          out.append("NaN"); break;
        }
    }

    int toDecimal(double v) {
        const std::uint64_t ubits = detail::double_to_raw_bits(v);
        const std::int64_t bits = static_cast<std::int64_t>(ubits);
        const std::int64_t t = bits & T_MASK;
        const int bq = static_cast<int>((ubits >> (P - 1)) & static_cast<std::uint64_t>(BQ_MASK));

        if (bq < BQ_MASK) {
            index_ = -1;
            if (bits < 0) {
                append('-');
            }
            if (bq != 0) {
                const int mq = -Q_MIN + 1 - bq;
                const std::int64_t c = C_MIN | t;
                // RG: This is section 8.3
                // NOTE: Here mq = -q
                if ((0 < mq) & (mq < P)) {
                    const std::int64_t f = c >> mq;
                    if ((f << mq) == c) {
                        return toChars(f, 0);
                    }
                }
                return toDecimalImpl(-mq, c, 0);
            }
            if (t != 0) {
                return t < C_TINY
                    ? toDecimalImpl(Q_MIN, 10 * t, -1)
                    : toDecimalImpl(Q_MIN, t, 0);
            }
            return bits == 0 ? PLUS_ZERO : MINUS_ZERO;
        }

        if (t != 0) {
            return NAN_VAL;
        }
        return bits > 0 ? PLUS_INF : MINUS_INF;
    }

    int toDecimalImpl(int q, std::int64_t c, int dk) {
        const int out = static_cast<int>(c) & 0x1;
        const std::int64_t cb = c << 2;
        const std::int64_t cbr = cb + 2;
        std::int64_t cbl = 0;
        int k = 0;

        if ((c != C_MIN) | (q == Q_MIN)) {
            cbl = cb - 2;
            k = MathUtils::flog10pow2(q);
        } else {
            cbl = cb - 1;
            k = MathUtils::flog10threeQuartersPow2(q);
        }

        const int h = q + MathUtils::flog2pow10(-k) + 2;

        const std::int64_t g1_val = MathUtils::g1(k);
        const std::int64_t g0_val = MathUtils::g0(k);

        const std::int64_t vb = rop(g1_val, g0_val, cb << h);
        const std::int64_t vbl = rop(g1_val, g0_val, cbl << h);
        const std::int64_t vbr = rop(g1_val, g0_val, cbr << h);

        const std::int64_t s = vb >> 2;
        if (s >= 100) {
            const std::int64_t sp10 = 10 * detail::multiply_high(
                s, static_cast<std::int64_t>(115'292'150'460'684'698ULL << 4));
            const std::int64_t tp10 = sp10 + 10;
            const bool upin = vbl + out <= (sp10 << 2);
            const bool wpin = ((tp10 << 2) + out) <= vbr;
            if (upin != wpin) {
                return toChars(upin ? sp10 : tp10, k);
            }
        }

        const std::int64_t t = s + 1;
        const bool uin = vbl + out <= (s << 2);
        const bool win = ((t << 2) + out) <= vbr;
        if (uin != win) {
            return toChars(uin ? s : t, k + dk);
        }

        const std::int64_t cmp = vb - ((s + t) << 1);
        return toChars((cmp < 0) || (cmp == 0 && ((s & 0x1) == 0)) ? s : t, k + dk);
    }

    static std::int64_t rop(std::int64_t g1_val, std::int64_t g0_val, std::int64_t cp) noexcept {
        const std::int64_t x1 = detail::multiply_high(g0_val, cp);
        const std::int64_t y0 = g1_val * cp;
        const std::int64_t y1 = detail::multiply_high(g1_val, cp);
        const std::uint64_t uy0 = static_cast<std::uint64_t>(y0);
        const std::uint64_t uz = (uy0 >> 1) + static_cast<std::uint64_t>(x1);
        const std::int64_t vbp = y1 + static_cast<std::int64_t>(uz >> 63);
        const std::uint64_t sticky = ((uz & static_cast<std::uint64_t>(MASK_63)) +
                                       static_cast<std::uint64_t>(MASK_63)) >> 63;
        return vbp | static_cast<std::int64_t>(sticky);
    }

    int toChars(std::int64_t f, int e) {
        int len = MathUtils::flog10pow2(64 - detail::count_leading_zeros(static_cast<std::uint64_t>(f)));
        if (f >= MathUtils::pow10(len)) {
            len += 1;
        }

        f *= MathUtils::pow10(H - len);
        e += len;

        const std::uint64_t uhm = static_cast<std::uint64_t>(
            detail::multiply_high(f, static_cast<std::int64_t>(193'428'131'138'340'668ULL))) >> 20;
        const std::int64_t hm = static_cast<std::int64_t>(uhm);
        const int l = static_cast<int>(f - 100'000'000LL * hm);
        const int h = static_cast<int>((static_cast<std::uint64_t>(hm) * 1'441'151'881ULL) >> 57);
        const int m = static_cast<int>(hm - 100'000'000LL * h);

        if (0 < e && e <= 7) {
            return toChars1(h, m, l, e);
        }
        if (-3 < e && e <= 0) {
            return toChars2(h, m, l, e);
        }
        return toChars3(h, m, l, e);
    }

    int toChars1(int h, int m, int l, int e) {
        appendDigit(h);
        int y = yVal(m);
        int i = 1;
        for (; i < e; ++i) {
            const std::uint32_t t = static_cast<std::uint32_t>(10 * y);
            appendDigit(static_cast<int>(t >> 28));
            y = static_cast<int>(t) & MASK_28;
        }
        append('.');
        for (; i <= 8; ++i) {
            const std::uint32_t t = static_cast<std::uint32_t>(10 * y);
            appendDigit(static_cast<int>(t >> 28));
            y = static_cast<int>(t) & MASK_28;
        }
        lowDigits(l);
        return NON_SPECIAL;
    }

    int toChars2(int h, int m, int l, int e) {
        appendDigit(0);
        append('.');
        for (; e < 0; ++e) {
            appendDigit(0);
        }
        appendDigit(h);
        append8Digits(m);
        lowDigits(l);
        return NON_SPECIAL;
    }

    int toChars3(int h, int m, int l, int e) {
        appendDigit(h);
        append('.');
        append8Digits(m);
        lowDigits(l);
        exponent(e - 1);
        return NON_SPECIAL;
    }

    void lowDigits(int l) {
        if (l != 0) {
            append8Digits(l);
        }
        removeTrailingZeroes();
    }

    void append8Digits(int m) {
        int y = yVal(m);
        for (int i = 0; i < 8; ++i) {
            const std::uint32_t t = static_cast<std::uint32_t>(10 * y);
            appendDigit(static_cast<int>(t >> 28));
            y = static_cast<int>(t) & MASK_28;
        }
    }

    void removeTrailingZeroes() noexcept {
        while (index_ >= 0 && chars_[index_] == '0') {
            --index_;
        }
        if (index_ >= 0 && chars_[index_] == '.') {
            ++index_;
        }
    }

    static int yVal(int a) noexcept {
        const std::uint64_t u = static_cast<std::uint64_t>(
            detail::multiply_high(
                static_cast<std::int64_t>(a + 1) << 28,
                static_cast<std::int64_t>(193'428'131'138'340'668ULL))) >> 20;
        return static_cast<int>(u) - 1;
    }

    void exponent(int e) {
        append('E');
        if (e < 0) {
            append('-');
            e = -e;
        }
        if (e < 10) {
            appendDigit(e);
            return;
        }
        if (e >= 100) {
            const int d = static_cast<int>((static_cast<std::uint32_t>(e) * 1'311U) >> 17);
            appendDigit(d);
            e -= 100 * d;
        }
        const int d = static_cast<int>((static_cast<std::uint32_t>(e) * 103U) >> 10);
        appendDigit(d);
        appendDigit(e - 10 * d);
    }

    void append(char c) noexcept {
        chars_[++index_] = c;
    }

    void appendDigit(int d) noexcept {
        chars_[++index_] = static_cast<char>('0' + d);
    }
};

} // namespace schubfach_java