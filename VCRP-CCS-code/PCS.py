from bn256 import G1, G2, GT
import random
import numpy as np
from polynomials import evaluate_univariate_polynomial_at_x, univariate_polynomial_division, bivariate_polynomial_division_x
import copy

class Univariate_polynomial_commitment_scheme:
    def __init__(self, max_degree_x, modulus):
        # 构造函数，初始化对象,这里的 max_degree_x实际上是最大度数加一
        self.max_degree_x = max_degree_x
        self.modulus = modulus

        # 秘密陷门，应当销毁
        self.alpha_x = random.randint(1, modulus)

        # 证明密钥, 高位在前
        self.pk = [G1.scalar_base_mult(pow(self.alpha_x, max_degree_x-1-i, modulus)) for i in range(max_degree_x)]
        print("self.pk:",self.pk)

        #验证密钥 g2^alpha
        self.vk_x = G2.scalar_base_mult(self.alpha_x)
        # print(len(self.pk))

    def univariate_commit(self, witness_univariate_polynomial):
        polynomial_degree = len(witness_univariate_polynomial)
        print("polynomial_degree",polynomial_degree)

        assert polynomial_degree <= self.max_degree_x, "多项式度数超出范围"
        # 先整最低项（常数项）
        # commitment = G1.scalar_mult(self.pk[-1], witness_univariate_polynomial[-1])
        # for i in range(polynomial_degree - 1):
        #     print("!!!!!!!!!!!!!!i,[-self.max_degree_x+i]:",i, -self.max_degree_x+i)
        #     commitment = G1.add(commitment, G1.scalar_mult(self.pk[-self.max_degree_x+i], witness_univariate_polynomial[i]))
        # print("!!!!!!!!!!!!!!!!!!!!!!!!!!!!commitment:",commitment)

        commitment = G1.scalar_base_mult(0)
        for i in range(polynomial_degree):
            commitment = G1.add(commitment, G1.scalar_mult(self.pk[-i-1], witness_univariate_polynomial[-i-1]))
        # print("!!!!!!!!!!!!!!!!!!!!!!!!!!!!commitment2:",commitment2)

        return commitment

    def univariate_prove(self, witness_univariate_polynomial, commit, tau_x, value):
        polynomial_degree = len(witness_univariate_polynomial)
        # 需要计算多项式q(x) =  (witness_univariate_polynomial - value)/(x-tau_x)

        numerator_polynomial = witness_univariate_polynomial[:]
        numerator_polynomial[-1] = numerator_polynomial[-1] - value
        denominator_polynomial = [1, -tau_x]
        proof_polynomial, remainder_polynomial = univariate_polynomial_division(numerator_polynomial, denominator_polynomial, self.modulus)
        print("证明多项式:", proof_polynomial)
        assert remainder_polynomial == [], "证明多项式生成失败"
        commit_proof_polynomial = self.univariate_commit(proof_polynomial)
        return commit_proof_polynomial



class Bivariate_polynomial_commitment_scheme:
    def __init__(self, max_degree_x, max_degree_y, modulus):
        # 构造函数，初始化对象
        self.max_degree_x = max_degree_x
        self.max_degree_y = max_degree_y
        self.modulus = modulus


        # 秘密陷门，应当销毁
        self.alpha_x = random.randint(1, modulus)
        self.alpha_y = random.randint(1, modulus)

        # 证明密钥
        self.pk = [[G1.scalar_base_mult(pow(self.alpha_x, max_degree_x-1-i, modulus) * pow(self.alpha_y, max_degree_y-1-j, modulus)) for j in range(max_degree_y)] for i in range(max_degree_x)]

        #验证密钥
        self.vk_x = G2.scalar_base_mult(self.alpha_x)
        self.vk_y = G2.scalar_base_mult(self.alpha_y)

        print(len(self.pk[0])) # 4
        print(len(self.pk))    # 2

    def univariate_commit_y(self, witness_univariate_polynomial_y):
        polynomial_degree = len(witness_univariate_polynomial_y)
        print("polynomial_degree",polynomial_degree)
        assert polynomial_degree <= self.max_degree_y, "多项式度数超出范围"

        commitment = G1.scalar_base_mult(0)
        for i in range(polynomial_degree):
            commitment = G1.add(commitment, G1.scalar_mult(self.pk[-1][-i-1], witness_univariate_polynomial_y[-i-1]))
        return commitment

    def bivariate_commit(self, witness_bivariate_polynomial):
        polynomial_degree_x = len(witness_bivariate_polynomial)
        polynomial_degree_y = len(witness_bivariate_polynomial[0])
        assert polynomial_degree_x <= self.max_degree_x, "多项式度数超出范围"
        assert polynomial_degree_y <= self.max_degree_y, "多项式度数超出范围"
        # 先初始化一下
        commitment = G1.scalar_base_mult(0)
        for i in range(polynomial_degree_x):
            for j in range(polynomial_degree_y):
                commitment = G1.add(commitment, G1.scalar_mult(self.pk[-i-1][-j-1], witness_bivariate_polynomial[-i-1][-j-1]))
        return commitment

    def prove(self, witness_bivariate_polynomial, commitment, tau_x, tau_y, value):
        polynomial_degree_x = len(witness_bivariate_polynomial)
        # 需要计算多项式q(x) =  (witness_bivariate_polynomial() - value)/(x-tau_x)
        numerator_polynomial = copy.deepcopy(witness_bivariate_polynomial)
        numerator_polynomial[-1][-1] = numerator_polynomial[-1][-1] - value
        denominator_polynomial_x = [1, -tau_x]
        proof_bivariate_polynomial_xy, remainder_polynomial_y = bivariate_polynomial_division_x(numerator_polynomial, denominator_polynomial_x)
        denominator_polynomial_y = [1, -tau_y]
        proof_univariate_polynomial, remainder_polynomial = univariate_polynomial_division(remainder_polynomial_y, denominator_polynomial_y, self.modulus)
        print("证明多项式:", proof_bivariate_polynomial_xy)
        print("证明多项式:", proof_univariate_polynomial)
        assert remainder_polynomial == [], "证明多项式生成失败"
        commitment_proof_bivariate_polynomial_xy = self.bivariate_commit(proof_bivariate_polynomial_xy)
        commitment_proof_univariate_polynomial_y = self.univariate_commit_y(proof_univariate_polynomial)
        return commitment_proof_bivariate_polynomial_xy, commitment_proof_univariate_polynomial_y




    def method(self, parameters):
        # 方法定义
        pass
