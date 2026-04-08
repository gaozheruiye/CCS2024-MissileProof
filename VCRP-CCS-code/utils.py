

# Get the set of powers of R, until but not including when the powers
# loop back to 1
# 获得子群，就是omega的子群
def get_power_cycle(r, modulus):
    o = [1, r]
    while o[-1] != 1:
        o.append((o[-1] * r) % modulus)
    return o[:-1]



def is_a_power_of_2(x):
    return True if x==1 else False if x%2 else is_a_power_of_2(x//2)
