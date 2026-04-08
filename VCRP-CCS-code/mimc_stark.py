from permuted_tree import merkelize, mk_branch, verify_branch, blake, mk_multi_branch, verify_multi_branch
from poly_utils import PrimeField
import time
from fft import fft
from fri import prove_low_degree, verify_low_degree_proof
from utils import get_power_cycle, get_pseudorandom_indices, is_a_power_of_2

modulus = 2**256 - 2**32 * 351 + 1
f = PrimeField(modulus)
nonresidue = 7

spot_check_security_factor = 80
extension_factor = 8

# Compute a MIMC permutation for some number of steps
def mimc(inp, steps, round_constants):
    # print(inp,steps,len(round_constants)) # 3 8192 64
    start_time = time.time()
    for i in range(steps-1):
        inp = (inp**3 + round_constants[i % len(round_constants)]) % modulus
    print("MIMC computed in %.4f sec" % (time.time() - start_time))
    return inp

# Generate a STARK for a MIMC calculation

# proof = mk_mimc_proof(INPUT, 2**LOGSTEPS, constants) #INPUT = 3  LOGSTEPS=13 len(constants)=64
def mk_mimc_proof(inp, steps, round_constants):
    start_time = time.time()
    # Some constraints to make our job easier
    assert steps <= 2**32 // extension_factor
    assert is_a_power_of_2(steps) and is_a_power_of_2(len(round_constants))
    assert len(round_constants) < steps

    precision = steps * extension_factor # = 8192 * 8 = 65536

    # Root of unity such that x^precision=1
    G2 = f.exp(7, (modulus-1)//precision) # G2可以理解成小Ω 65536
    # G2: 41913712888260089065520476180880993127517355946012995597287997778376518235852
    # precision: 65536
    # steps: 8192

    # Root of unity such that x^steps=1
    skips = precision // steps # skips 8
    G1 = f.exp(G2, skips) # G1可以理解成小Ω 8192
    # G1 52385872884726791253865540700463298617424832776540347907885486506119802718239

    # print("skips",skips)
    # print("G1",G1)

    # Powers of the higher-order root of unity
    # xs 是w_65536为底 的65536个根，是未来计算的横坐标
    xs = get_power_cycle(G2, modulus)
    # last_step_position 是w_65536为底 的65536个根，是未来计算的横坐标
    last_step_position = xs[(steps-1)*extension_factor] # =xs[8191*8]=xs[65528]

    # print("xs",len(xs)) # 65536
    # print((steps-1)*extension_factor) # 65528
    # print(last_step_position) # 99156280100417342118625748992725903442444964600303228081954145605653252733744

    # Generate the computational trace
    computational_trace = [inp] # 运算轨迹，
    # print(computational_trace)
    for i in range(steps-1):
        computational_trace.append(
            (computational_trace[-1]**3 + round_constants[i % len(round_constants)]) % modulus
        )
    output = computational_trace[-1]
    # print(len(computational_trace)) #运算轨迹长度最后是8192
    print('Done generating computational trace')#########################
    start_time = time.time()
    # Interpolate the computational trace into a polynomial P, with each step
    # along a successive power of G1
    # computational_trace_polynomial是将运算轨迹傅里叶逆变换得到的多项式。度数为8192
    computational_trace_polynomial = fft(computational_trace, modulus, G1, inv=True)
    # print(len(computational_trace_polynomial)) 8192

    # p_evaluations是computational_trace_polynomial在65536个点上的取值
    p_evaluations = fft(computational_trace_polynomial, modulus, G2)
    # print(len(p_evaluations)) #65536
    print('Converted computational steps into a polynomial and low-degree extended it')


    skips2 = steps // len(round_constants) # 8192/64=128
    # skip的目标是把根的阶数调整，像这里就是调整到len(round_constants)=64阶
    # print("skips2",skips2) # 128
    # print(len(round_constants)) #64

    # constants_mini_polynomial是将round_constants傅里叶逆变换得到的多项式。度数为64
    constants_mini_polynomial = fft(round_constants, modulus, f.exp(G1, skips2), inv=True)
    # print(len(constants_mini_polynomial)) # 64
    #constants_polynomial是 constants_mini_polynomial 扩展，从度数为64扩展到了8192，后面没用到，不知道干啥的。
    constants_polynomial = [0 if i % skips2 else constants_mini_polynomial[i//skips2] for i in range(steps)]
    # print(len(constants_polynomial)) # 8192
    # 先不管 没看懂。阶数应该是65536/128=512，是fft，所以应该是求值，具体的话应该是计算constants_mini_polynomial在512xs处的值。
    constants_mini_extension = fft(constants_mini_polynomial, modulus, f.exp(G2, skips2))
    # print(len(constants_mini_extension)) # 512
    print('Converted round constants into a polynomial and low-degree extended it')
    end_time = time.time()

    print("程序运行时间：%.2f秒" % (end_time - start_time))
    # Create the composed polynomial such that
    # C(P(x), P(g1*x), K(x)) = P(g1*x) - P(x)**3 - K(x)
    # # # C函数的求值 65536
    # c_of_p_evaluations[0] = (p_evaluations[(0+8)%precision] -
    #                           f.exp(p_evaluations[0], 3) -
    #                           constants_mini_extension[0 % len(constants_mini_extension)]) % modulus
    # c_of_p_evaluations[1] = (p_evaluations[(1+8)%65536] -
    #                           f.exp(p_evaluations[1], 3) -
    #                           constants_mini_extension[1 % 512]) % modulus

    # c_of_p_evaluations是C(P)函数在g^1-65536上的取值。它的特点在于每8个点就有一个0。但是最后15个点是不满足的。
    c_of_p_evaluations = [(p_evaluations[(i+extension_factor)%precision] -
                              f.exp(p_evaluations[i], 3) -
                              constants_mini_extension[i % len(constants_mini_extension)])
                          % modulus for i in range(precision)]
    # print(c_of_p_evaluations)

    # print(len(c_of_p_evaluations)) # 65536
    print('Computed C(P, K) polynomial')

    # Compute D(x) = C(P(x), P(g1*x), K(x)) / Z(x)
    # Z(x) = (x^steps - 1) / (x - x_atlast_step) = (x^8192 - 1) / (x - g^65528)
    # Z(x)可以这样被理解：它在每8个x中有一个为0，但是，最后一个不为0.
    # Z(x)中(x^steps - 1)可以这样理解：先抛开(x - x_atlast_step)不看。
    # Z(x) = (x-g2^0)(x-g2^8)...(x-g2^65536)=(x^8192 - 1)。
    # x_atlast_step = g^65528

    # 搞不明白为啥这里有-1.
    # (i * steps) % precision只有8种取值 0, 8192, 16384, 24576, 32768, 40960, 49152, 57344
    # xs[(i * steps) % precision] 相当于是小Ω 8
    z_num_evaluations = [xs[(i * steps) % precision] - 1 for i in range(precision)]
    # print([(i * steps) % precision for i in range(precision)])
    # print(xs[0]-1)
    z_num_inv = f.multi_inv(z_num_evaluations)
    # print(z_num_evaluations[1]*z_num_inv[1] % modulus)
    # print(z_num_inv[0])
    # z_den_evaluations它是Z（x）的分母。
    z_den_evaluations = [xs[i] - last_step_position for i in range(precision)]

    # z_num_inv是z_num_evaluations的逆 其实就是Q(x)，zd * zn就是Z(x)的逆。
    d_evaluations = [cp * zd * zni % modulus for cp, zd, zni in zip(c_of_p_evaluations, z_den_evaluations, z_num_inv)]
    print('Computed D polynomial')
    # print(d_evaluations)
    # print(len(z_num_evaluations)) # 65536
    # print(len(z_num_inv)) # 65536
    # print(len(z_den_evaluations)) # 65536
    # print(len(d_evaluations)) # 65536
    # last_step_position = xs[(steps-1)*extension_factor] # =xs[8191*8]=xs[65528]



    # Compute interpolant of ((1, input), (x_atlast_step, output))
    interpolant = f.lagrange_interp_2([1, last_step_position], [inp, output])
    i_evaluations = [f.eval_poly_at(interpolant, x) for x in xs]

    zeropoly2 = f.mul_polys([-1, 1], [-last_step_position, 1])
    inv_z2_evaluations = f.multi_inv([f.eval_poly_at(zeropoly2, x) for x in xs])

    b_evaluations = [((p - i) * invq) % modulus for p, i, invq in zip(p_evaluations, i_evaluations, inv_z2_evaluations)]
    print('Computed B polynomial')

    # Compute their Merkle root
    mtree = merkelize([pval.to_bytes(32, 'big') +
                       dval.to_bytes(32, 'big') +
                       bval.to_bytes(32, 'big') for
                       pval, dval, bval in zip(p_evaluations, d_evaluations, b_evaluations)])
    print('Computed hash root')

    # Based on the hashes of P, D and B, we select a random linear combination
    # of P * x^steps, P, B * x^steps, B and D, and prove the low-degreeness of that,
    # instead of proving the low-degreeness of P, B and D separately
    k1 = int.from_bytes(blake(mtree[1] + b'\x01'), 'big')
    k2 = int.from_bytes(blake(mtree[1] + b'\x02'), 'big')
    k3 = int.from_bytes(blake(mtree[1] + b'\x03'), 'big')
    k4 = int.from_bytes(blake(mtree[1] + b'\x04'), 'big')

    # Compute the linear combination. We don't even both calculating it in
    # coefficient form; we just compute the evaluations
    G2_to_the_steps = f.exp(G2, steps)
    powers = [1]
    for i in range(1, precision):
        powers.append(powers[-1] * G2_to_the_steps % modulus)

    l_evaluations = [(d_evaluations[i] +
                      p_evaluations[i] * k1 + p_evaluations[i] * k2 * powers[i] +
                      b_evaluations[i] * k3 + b_evaluations[i] * powers[i] * k4) % modulus
                      for i in range(precision)]

    l_mtree = merkelize(l_evaluations)
    print('Computed random linear combination')

    # Do some spot checks of the Merkle tree at pseudo-random coordinates, excluding
    # multiples of `extension_factor`
    branches = []
    samples = spot_check_security_factor
    positions = get_pseudorandom_indices(l_mtree[1], precision, samples,
                                         exclude_multiples_of=extension_factor)
    augmented_positions = sum([[x, (x + skips) % precision] for x in positions], [])
    #for pos in positions:
    #    branches.append(mk_branch(mtree, pos))
    #    branches.append(mk_branch(mtree, (pos + skips) % precision))
    #    branches.append(mk_branch(l_mtree, pos))
    print('Computed %d spot checks' % samples)

    # Return the Merkle roots of P and D, the spot check Merkle proofs,
    # and low-degree proofs of P and D
    o = [mtree[1],
         l_mtree[1],
         mk_multi_branch(mtree, augmented_positions),
         mk_multi_branch(l_mtree, positions),
         prove_low_degree(l_evaluations, G2, steps * 2, modulus, exclude_multiples_of=extension_factor)]
    print("STARK computed in %.4f sec" % (time.time() - start_time))

    return o

# Verifies a STARK
def verify_mimc_proof(inp, steps, round_constants, output, proof):
    m_root, l_root, main_branches, linear_comb_branches, fri_proof = proof
    start_time = time.time()
    assert steps <= 2**32 // extension_factor
    assert is_a_power_of_2(steps) and is_a_power_of_2(len(round_constants))
    assert len(round_constants) < steps

    precision = steps * extension_factor

    # Get (steps)th root of unity
    G2 = f.exp(7, (modulus-1)//precision)
    skips = precision // steps

    # Gets the polynomial representing the round constants
    skips2 = steps // len(round_constants)
    constants_mini_polynomial = fft(round_constants, modulus, f.exp(G2, extension_factor * skips2), inv=True)

    # Verifies the low-degree proofs
    assert verify_low_degree_proof(l_root, G2, fri_proof, steps * 2, modulus, exclude_multiples_of=extension_factor)

    # Performs the spot checks
    k1 = int.from_bytes(blake(m_root + b'\x01'), 'big')
    k2 = int.from_bytes(blake(m_root + b'\x02'), 'big')
    k3 = int.from_bytes(blake(m_root + b'\x03'), 'big')
    k4 = int.from_bytes(blake(m_root + b'\x04'), 'big')
    samples = spot_check_security_factor
    positions = get_pseudorandom_indices(l_root, precision, samples,
                                         exclude_multiples_of=extension_factor)
    augmented_positions = sum([[x, (x + skips) % precision] for x in positions], [])
    last_step_position = f.exp(G2, (steps - 1) * skips)
    main_branch_leaves = verify_multi_branch(m_root, augmented_positions, main_branches)
    linear_comb_branch_leaves = verify_multi_branch(l_root, positions, linear_comb_branches)
    for i, pos in enumerate(positions):
        x = f.exp(G2, pos)
        x_to_the_steps = f.exp(x, steps)
        mbranch1 = main_branch_leaves[i*2]
        mbranch2 = main_branch_leaves[i*2+1]
        l_of_x = int.from_bytes(linear_comb_branch_leaves[i], 'big')

        p_of_x = int.from_bytes(mbranch1[:32], 'big')
        p_of_g1x = int.from_bytes(mbranch2[:32], 'big')
        d_of_x = int.from_bytes(mbranch1[32:64], 'big')
        b_of_x = int.from_bytes(mbranch1[64:], 'big')

        zvalue = f.div(f.exp(x, steps) - 1,
                       x - last_step_position)
        k_of_x = f.eval_poly_at(constants_mini_polynomial, f.exp(x, skips2))

        # Check transition constraints C(P(x)) = Z(x) * D(x)
        assert (p_of_g1x - p_of_x ** 3 - k_of_x - zvalue * d_of_x) % modulus == 0

        # Check boundary constraints B(x) * Q(x) + I(x) = P(x)
        interpolant = f.lagrange_interp_2([1, last_step_position], [inp, output])
        zeropoly2 = f.mul_polys([-1, 1], [-last_step_position, 1])
        assert (p_of_x - b_of_x * f.eval_poly_at(zeropoly2, x) -
                f.eval_poly_at(interpolant, x)) % modulus == 0

        # Check correctness of the linear combination
        assert (l_of_x - d_of_x -
                k1 * p_of_x - k2 * p_of_x * x_to_the_steps -
                k3 * b_of_x - k4 * b_of_x * x_to_the_steps) % modulus == 0

    print('Verified %d consistency checks' % spot_check_security_factor)
    print('Verified STARK in %.4f sec' % (time.time() - start_time))
    return True
