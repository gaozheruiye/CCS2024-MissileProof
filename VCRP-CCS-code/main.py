from bn256 import G1, G2, GT
from poly_utils import PrimeField
import time
from utils import get_power_cycle
from PCS import Univariate_polynomial_commitment_scheme, Bivariate_polynomial_commitment_scheme
from Lagrange_interpolation import univariate_lagrange_interpolation_coefficients, bivariate_lagrange_interpolation_coefficients
from polynomials import univariate_multiply_polynomials, gen_bivariate_polynomial_u_xy, phase_three, evaluate_univariate_polynomial_at_x, evaluate_bivariate_polynomial_at_x_y, mod_inverse
import random

modulus = 2**256 - 2**32 * 351 + 1
ORDER = 21888242871839275222246405745257275088548364400416034343698204186575808495617
# bn256的阶减1不能整除2的很高次方，所以这个代码并没有实现FFT和二元的FFT，我测算了PCS的开销和PIOP的开销，然后加起来，实际上确实应该用bls12381的库的。
# PIOP里面的模数是modulus = 2**256 - 2**32 * 351 + 1，数量级和order是差不多的

# print(hex(modulus))
# print(modulus)
f = PrimeField(modulus)



# k1, g1 = G1.random_g1()
# k2, g2 = G2.random_g2()

# gt = GT.pair(g1, g2)

# print(gt.marshal().hex())



#将输入向量的每个元素转换为其二进制形式并输出到矩阵中
def decompose(secret_vector, l, n):
    binary_matrix = [[0 for i in range(l)] for j in range(n)]
    # 创建一个空矩阵
    binary_matrix = []

    for num in secret_vector:
        # 将数字转换为二进制并填充到最大位数
        binary_representation = list(map(int, bin(num)[2:].zfill(n)))
        # 添加到矩阵中
        binary_matrix.append(binary_representation)
    for j in range(n):
        for i in range(l):
            binary_matrix[i][j] *= 2**j
    # print(binary_matrix)
    return binary_matrix



# 与文章中不同的是没有实现二元的FFT方法，该方法的开销是通过理论推导得来的
def main_PIOP(modulus):
    # 0. 基础参数生成：
    # 向量长度
    l = 2
    # 范围
    n = 4

    secret_vector = [15,6]

    two_d_decomposition_matrix = decompose(secret_vector, l, n)
    #单位根
    omega_l = f.exp(7, (modulus-1)//l)
    omega_n = f.exp(7, (modulus-1)//n)
    #横坐标
    xs = get_power_cycle(omega_l, modulus)
    ys = get_power_cycle(omega_n, modulus)
    univariate_polynomial_f_x = univariate_lagrange_interpolation_coefficients(xs, secret_vector, modulus)
    # print(univariate_polynomial_f_x)
    # 将二维数组一维化
    one_d_binary_matrix = [item for sublist in two_d_decomposition_matrix for item in sublist]
    bivariate_polynomial_m_xy = bivariate_lagrange_interpolation_coefficients(xs, ys, one_d_binary_matrix, modulus)
    # bivariate_polynomial_u_xy是真正要用的，bivariate_polynomial_upie_xy 是它的偏移多项式
    bivariate_polynomial_u_xy = gen_bivariate_polynomial_u_xy(bivariate_polynomial_m_xy, univariate_polynomial_f_x, l, n, modulus)
    list_p = [ 2**i for i in range(n)]
    # print(list_p)

    univariate_polynomial_p_y = univariate_lagrange_interpolation_coefficients(ys, list_p, modulus)
    # 随机数tau_r，文中写的是在计算出M*之后verifier发送给证明者，实际上先后顺序是无所谓的，因为Prover并没有提交M*的承诺
    # 为什么tau_r可以先给？因为m已经被承诺过了，M只是一个中间量，其实不重要。
    tau_r =  1324564152164
    tau_x = 534564
    tau_y = 658748961
    univariate_polynomial_e_x, value_Mxing, vanishing_polynomial_vHl_x, vanishing_polynomial_vHn_y, univariate_polynomial_q_y, univariate_polynomial_g_y = \
        phase_three(bivariate_polynomial_m_xy, univariate_polynomial_p_y, xs, ys, tau_r, tau_x,tau_y, l, n, modulus)




    value_m = evaluate_bivariate_polynomial_at_x_y(bivariate_polynomial_m_xy, tau_x,tau_y)
    value_u = evaluate_bivariate_polynomial_at_x_y(bivariate_polynomial_u_xy,tau_x,tau_y)
    value_f = evaluate_univariate_polynomial_at_x(univariate_polynomial_f_x, tau_x)
    value_p = evaluate_univariate_polynomial_at_x(univariate_polynomial_p_y, tau_y)
    value_e = evaluate_univariate_polynomial_at_x(univariate_polynomial_e_x, tau_x)
    value_vHl = evaluate_univariate_polynomial_at_x(vanishing_polynomial_vHl_x, tau_x)
    value_vHn = evaluate_univariate_polynomial_at_x(vanishing_polynomial_vHn_y, tau_y)
    value_q = evaluate_univariate_polynomial_at_x(univariate_polynomial_q_y, tau_y)
    value_g = evaluate_univariate_polynomial_at_x(univariate_polynomial_g_y, tau_y)


    # 验证者验证
    assert value_m % modulus == (tau_y * value_u + mod_inverse(n, modulus)*value_f)% modulus, "验证失败"
    assert (value_e * value_vHl) % modulus == value_Mxing % modulus
    # print((value_m * (value_m - value_p) * (pow(tau_r,n, modulus)-pow(tau_y, n, modulus))) % modulus)
    # print((value_q * value_vHn + tau_y* value_g + value_Mxing * mod_inverse(n, modulus)) % modulus)
    assert (value_m * (value_m - value_p) * (pow(tau_r,n, modulus)-pow(tau_y, n, modulus)) * mod_inverse(tau_r - tau_y, modulus)) % modulus == \
        (value_q * value_vHn + tau_y* value_g + value_Mxing * mod_inverse(n, modulus)) % modulus


    # print(one_d_binary_matrix)
    # print(bivariate_polynomial_m_xy)



def main_univariate_PCS(modulus):
    single_PCS(modulus)
    batch_PCS(modulus)

def single_PCS(modulus):
    # setup of PCS
    l = 2  # 向量长度
    n = 4  # 范围
    tau_x = 2    # 随机挑战
    unimax_degree_x = 4
    univariate_PCS = Univariate_polynomial_commitment_scheme(unimax_degree_x, modulus)
    random_univariate_polynomial_r = [1,21, 3]
    commitment_r = univariate_PCS.univariate_commit(random_univariate_polynomial_r)
    value_r = evaluate_univariate_polynomial_at_x(random_univariate_polynomial_r, tau_x)
    print(value_r) # 4
    proof_r = univariate_PCS.univariate_prove(random_univariate_polynomial_r,commitment_r, tau_x, value_r)

    GT.pair(proof_r, G2.add(univariate_PCS.vk_x ,G2.scalar_base_mult((-tau_x)%modulus)))
    GT.pair(G1.add(commitment_r, G1.scalar_base_mult( (- value_r)%modulus)), G2.scalar_base_mult(1))
    print(proof_r)
    print(univariate_PCS.pk[1])


    # 验证者工作：
    assert GT.pair(proof_r, G2.add(univariate_PCS.vk_x ,G2.scalar_base_mult((-tau_x)%modulus))) == GT.pair(G1.add(commitment_r, G1.scalar_base_mult( (- value_r)%modulus)), G2.scalar_base_mult(1)), "验证失败"

def batch_PCS(modulus):
    # setup of PCS
    l = 2  # 向量长度
    n = 4  # 范围
    tau_x = 2    # 随机挑战
    uni_max_degree_x = 4
    univariate_PCS = Univariate_polynomial_commitment_scheme(uni_max_degree_x, modulus)
    # 多项式的个数
    num_polynomial = 4
    # 默认所有多项式的度数都是最大度数
    # 产生随机多项式
    random_univariate_polynomial_Set = [[random.randint(0,modulus) for i in range(uni_max_degree_x)] for j in range(num_polynomial)]
    commitments = [0] * num_polynomial
    values = [0] * num_polynomial
    sum_polynomial = [0] * uni_max_degree_x
    commitment_set = G1.scalar_base_mult(0)

    alpha = 315165 #随机组合挑战

    for k in range(num_polynomial):
        commitments[k] = univariate_PCS.univariate_commit(random_univariate_polynomial_Set[k])
        values[k] = evaluate_univariate_polynomial_at_x(random_univariate_polynomial_Set[k], tau_x)
        commitment_set = G1.add(commitment_set,G1.scalar_mult(commitments[k],pow(alpha,k,modulus)))
        for i in range(uni_max_degree_x):
            sum_polynomial[i] += pow(alpha,k,modulus) * random_univariate_polynomial_Set[k][i]
    sum_value = evaluate_univariate_polynomial_at_x(sum_polynomial, tau_x)

    proof_set = univariate_PCS.univariate_prove(sum_polynomial,commitment_set, tau_x, sum_value)
    print(values)

    # 证明者把承诺和值和证明都发送给验证者
    # 验证者工作：
    # 先在本地组合多项式和值
    # 接着验证证明
    V_commitment_set = G1.scalar_base_mult(0)
    V_sum_value = 0
    for k in range(num_polynomial):
        V_commitment_set = G1.add(V_commitment_set,G1.scalar_mult(commitments[k],pow(alpha,k,modulus)))
        V_sum_value += pow(alpha,k,modulus) * values[k]

    assert GT.pair(proof_set, G2.add(univariate_PCS.vk_x ,G2.scalar_base_mult((-tau_x)%modulus))) == GT.pair(G1.add(V_commitment_set, G1.scalar_base_mult( (- V_sum_value)%modulus)), G2.scalar_base_mult(1)), "验证失败"

def main_bivariate_PCS(modulus):

    # setup of PCS
    bi_max_degree_x = 2
    bi_max_degree_y = 4
    tau_x = random.randint(1, modulus)    # 随机挑战
    tau_y = random.randint(1, modulus)   # 随机挑战
    bivariate_PCS = Bivariate_polynomial_commitment_scheme(bi_max_degree_x, bi_max_degree_y, modulus)
    # random_bivariate_polynomial_r = [[1,2,3],[4,5,6]] # x*y^2 + 2xy+3+4y^2 + 5y + 6
    random_bivariate_polynomial_r = [[0] * bi_max_degree_y for i in range(bi_max_degree_x)]
    for i in range(bi_max_degree_x):
        for j in range(bi_max_degree_y):
            random_bivariate_polynomial_r[i][j] = random.randint(1, modulus) # x*y^2 + 2xy+3+4y^2 + 5y + 6

    commitment_r = bivariate_PCS.bivariate_commit(random_bivariate_polynomial_r)
    value_r = evaluate_bivariate_polynomial_at_x_y(random_bivariate_polynomial_r, tau_x, tau_y)
    # print(value_r) # 4
    commitment_proof_bivariate_polynomial_xy, commitment_proof_univariate_polynomial_y = bivariate_PCS.prove(random_bivariate_polynomial_r,commitment_r, tau_x, tau_y, value_r)

    # 验证者工作：
    assert GT.add(GT.pair(commitment_proof_bivariate_polynomial_xy, G2.add(bivariate_PCS.vk_x ,G2.scalar_base_mult((-tau_x)%modulus))),\
           GT.pair(commitment_proof_univariate_polynomial_y, G2.add(bivariate_PCS.vk_y ,G2.scalar_base_mult((-tau_y)%modulus)))) \
        == GT.pair(G1.add(commitment_r, G1.scalar_base_mult( (- value_r)%modulus)), G2.scalar_base_mult(1)), "验证失败"



if __name__ == "__main__":
    main_PIOP(modulus)
    # main_univariate_PCS(ORDER)
    # main_bivariate_PCS(ORDER)



















# #插值的最小的x坐标，即omega_{l}
# omega_x = f.exp(3, (modulus-1)//l)
# print("(modulus-1)//l",(modulus-1)//2)
# print("(modulus-1)%l",(modulus-1)%l)
# omega_y = f.exp(3, (modulus-1)//n)
# print("(modulus-1)%n",(modulus-1)%n)
# xs = get_power_cycle(omega_x, modulus) # x坐标集合, omega^0....omega^{l-1}
# print(omega_y)
# # ys = get_power_cycle(omega_y, modulus) # y坐标集合
# # print((modulus-1)%l)



