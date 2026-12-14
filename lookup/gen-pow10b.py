from decimal import Decimal, getcontext
import math

# Range of decimal exponents [K_min, K_max] from the paper: [-324, 292]
# We need 10^-k as our scaling factor.
# So for k = -324 we store 10^-(-324) = 10^324 as our scaling factor.
dec_exp_min = -324
dec_exp_max =  292

getcontext().prec = 100

def schubfach_g(k: int):
    e = -k
    val = Decimal(10) ** e
    log2_floor = math.floor(e * math.log2(10))
    r = log2_floor - 125
    beta = val * (Decimal(2) ** (-r))
    g = int(beta.to_integral_value(rounding="ROUND_FLOOR")) + 1
    g1 = g >> 63             # RG: / 2**63
    g0 = g & ((1 << 63) - 1) # RG: trick to do modulo 2**63
    #return r, g, hex(g1), hex(g0)
    print(f"0x{g1:016x} 0x{g0:016x} e={e} k={k}")
    # TEST:
    #print(10**e)        # overflow at e=309
    #print(f"{10**e:e}") # overflow at e=309
    # Decimal handles wide exponents cleanly
    print(f"{Decimal(10) ** e:.0e}")

print("NOTE: Lookup table stores 10^-k:")
#for k in range(dec_exp_min, dec_exp_max + 1):
for k in range(dec_exp_max, dec_exp_min - 1, -1):
    schubfach_g(k)
