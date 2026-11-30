/*
Part of NMPC. Distributed under the MIT licence: see LICENSE in the root of
the repository.
*/

#ifndef NMPC_SOLVER_H
#define NMPC_SOLVER_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <type_traits>

#include "NMPC/BoxQP.h"
#include "NMPC/Options.h"
#include "NMPC/Problem.h"
#include "NMPC/Result.h"
#include "NMPC/Workspace.h"

#if defined(__GNUC__) || defined(__clang__)
#define NMPC_NOINLINE __attribute__((noinline))
#elif defined(_MSC_VER)
#define NMPC_NOINLINE __declspec(noinline)
#else
#define NMPC_NOINLINE
#endif

namespace NMPC {

namespace detail {

/*
Unpacked register-blocked small-matrix kernels for column-major matrices. Tiling
output blocks (4 x 4 in float, 4 x 2 in double to stay inside 16 double
registers on fpv5-d16) cuts operand loads from 2.0 down to 0.5-0.75 per FMA
with zero packing or stack buffers, uses compile-time strides, and auto-
vectorizes cleanly on desktop CPUs.
*/
template <class T, int K, int M, int N, bool Accumulate>
void matmul_tn(const Matrix<T, K, M>& A, const Matrix<T, K, N>& B,
               Matrix<T, M, N>& C) {
  const T* a_data = A.data();
  const T* b_data = B.data();
  auto init = [&](int row, int col) -> T {
    if constexpr (Accumulate) {
      return C(row, col);
    } else {
      (void)row;
      (void)col;
      return T(0);
    }
  };
  int j = 0;
  if constexpr (sizeof(T) <= 4) {
    for (; j + 4 <= N; j += 4) {
      const T* b0 = b_data + std::ptrdiff_t(j) * K;
      const T* b1 = b0 + K;
      const T* b2 = b1 + K;
      const T* b3 = b2 + K;
      int i = 0;
      for (; i + 4 <= M; i += 4) {
        const T* a0 = a_data + std::ptrdiff_t(i) * K;
        const T* a1 = a0 + K;
        const T* a2 = a1 + K;
        const T* a3 = a2 + K;
        T c00 = init(i + 0, j + 0), c10 = init(i + 1, j + 0),
          c20 = init(i + 2, j + 0), c30 = init(i + 3, j + 0);
        T c01 = init(i + 0, j + 1), c11 = init(i + 1, j + 1),
          c21 = init(i + 2, j + 1), c31 = init(i + 3, j + 1);
        T c02 = init(i + 0, j + 2), c12 = init(i + 1, j + 2),
          c22 = init(i + 2, j + 2), c32 = init(i + 3, j + 2);
        T c03 = init(i + 0, j + 3), c13 = init(i + 1, j + 3),
          c23 = init(i + 2, j + 3), c33 = init(i + 3, j + 3);
        for (int k = 0; k < K; k++) {
          const T av0 = a0[k], av1 = a1[k], av2 = a2[k], av3 = a3[k];
          const T bv0 = b0[k];
          c00 += av0 * bv0;
          c10 += av1 * bv0;
          c20 += av2 * bv0;
          c30 += av3 * bv0;
          const T bv1 = b1[k];
          c01 += av0 * bv1;
          c11 += av1 * bv1;
          c21 += av2 * bv1;
          c31 += av3 * bv1;
          const T bv2 = b2[k];
          c02 += av0 * bv2;
          c12 += av1 * bv2;
          c22 += av2 * bv2;
          c32 += av3 * bv2;
          const T bv3 = b3[k];
          c03 += av0 * bv3;
          c13 += av1 * bv3;
          c23 += av2 * bv3;
          c33 += av3 * bv3;
        }
        C(i + 0, j + 0) = c00;
        C(i + 1, j + 0) = c10;
        C(i + 2, j + 0) = c20;
        C(i + 3, j + 0) = c30;
        C(i + 0, j + 1) = c01;
        C(i + 1, j + 1) = c11;
        C(i + 2, j + 1) = c21;
        C(i + 3, j + 1) = c31;
        C(i + 0, j + 2) = c02;
        C(i + 1, j + 2) = c12;
        C(i + 2, j + 2) = c22;
        C(i + 3, j + 2) = c32;
        C(i + 0, j + 3) = c03;
        C(i + 1, j + 3) = c13;
        C(i + 2, j + 3) = c23;
        C(i + 3, j + 3) = c33;
      }
      for (; i < M; i++) {
        const T* a0 = a_data + std::ptrdiff_t(i) * K;
        T c0 = init(i, j + 0), c1 = init(i, j + 1), c2 = init(i, j + 2),
          c3 = init(i, j + 3);
        for (int k = 0; k < K; k++) {
          const T av = a0[k];
          c0 += av * b0[k];
          c1 += av * b1[k];
          c2 += av * b2[k];
          c3 += av * b3[k];
        }
        C(i, j + 0) = c0;
        C(i, j + 1) = c1;
        C(i, j + 2) = c2;
        C(i, j + 3) = c3;
      }
    }
  } else {
    for (; j + 2 <= N; j += 2) {
      const T* b0 = b_data + std::ptrdiff_t(j) * K;
      const T* b1 = b0 + K;
      int i = 0;
      for (; i + 4 <= M; i += 4) {
        const T* a0 = a_data + std::ptrdiff_t(i) * K;
        const T* a1 = a0 + K;
        const T* a2 = a1 + K;
        const T* a3 = a2 + K;
        T c00 = init(i + 0, j + 0), c10 = init(i + 1, j + 0),
          c20 = init(i + 2, j + 0), c30 = init(i + 3, j + 0);
        T c01 = init(i + 0, j + 1), c11 = init(i + 1, j + 1),
          c21 = init(i + 2, j + 1), c31 = init(i + 3, j + 1);
        for (int k = 0; k < K; k++) {
          const T av0 = a0[k], av1 = a1[k], av2 = a2[k], av3 = a3[k];
          const T bv0 = b0[k];
          c00 += av0 * bv0;
          c10 += av1 * bv0;
          c20 += av2 * bv0;
          c30 += av3 * bv0;
          const T bv1 = b1[k];
          c01 += av0 * bv1;
          c11 += av1 * bv1;
          c21 += av2 * bv1;
          c31 += av3 * bv1;
        }
        C(i + 0, j + 0) = c00;
        C(i + 1, j + 0) = c10;
        C(i + 2, j + 0) = c20;
        C(i + 3, j + 0) = c30;
        C(i + 0, j + 1) = c01;
        C(i + 1, j + 1) = c11;
        C(i + 2, j + 1) = c21;
        C(i + 3, j + 1) = c31;
      }
      for (; i < M; i++) {
        const T* a0 = a_data + std::ptrdiff_t(i) * K;
        T c0 = init(i, j + 0), c1 = init(i, j + 1);
        for (int k = 0; k < K; k++) {
          const T av = a0[k];
          c0 += av * b0[k];
          c1 += av * b1[k];
        }
        C(i, j + 0) = c0;
        C(i, j + 1) = c1;
      }
    }
  }
  for (; j < N; j++) {
    const T* b0 = b_data + std::ptrdiff_t(j) * K;
    int i = 0;
    for (; i + 4 <= M; i += 4) {
      const T* a0 = a_data + std::ptrdiff_t(i) * K;
      const T* a1 = a0 + K;
      const T* a2 = a1 + K;
      const T* a3 = a2 + K;
      T c0 = init(i + 0, j), c1 = init(i + 1, j), c2 = init(i + 2, j),
        c3 = init(i + 3, j);
      for (int k = 0; k < K; k++) {
        const T bv = b0[k];
        c0 += a0[k] * bv;
        c1 += a1[k] * bv;
        c2 += a2[k] * bv;
        c3 += a3[k] * bv;
      }
      C(i + 0, j) = c0;
      C(i + 1, j) = c1;
      C(i + 2, j) = c2;
      C(i + 3, j) = c3;
    }
    for (; i < M; i++) {
      const T* a0 = a_data + std::ptrdiff_t(i) * K;
      T c0 = init(i, j);
      for (int k = 0; k < K; k++) {
        c0 += a0[k] * b0[k];
      }
      C(i, j) = c0;
    }
  }
}

template <class T, int M, bool Accumulate, bool Mirror, bool Self = false>
void matmul_tn_upper_raw(const T* a_data, const T* b_data, int depth,
                         Matrix<T, M, M>& C) {
  if constexpr (Self) {
    (void)b_data;
  }
  const T* rhs_data = Self ? a_data : b_data;
  auto init = [&](int row, int col) -> T {
    if constexpr (Accumulate) {
      return C(row, col);
    } else {
      (void)row;
      (void)col;
      return T(0);
    }
  };
  auto store = [&](int row, int col, T val) {
    C(row, col) = val;
    if constexpr (Mirror) {
      if (row != col) {
        C(col, row) = val;
      }
    }
  };
  int j = 0;
  if constexpr (sizeof(T) <= 4) {
    for (; j + 4 <= M; j += 4) {
      const T* b0 = rhs_data + std::ptrdiff_t(j) * depth;
      const T* b1 = b0 + depth;
      const T* b2 = b1 + depth;
      const T* b3 = b2 + depth;
      int i = 0;
      for (; i + 4 <= j; i += 4) {
        const T* a0 = a_data + std::ptrdiff_t(i) * depth;
        const T* a1 = a0 + depth;
        const T* a2 = a1 + depth;
        const T* a3 = a2 + depth;
        T c00 = init(i + 0, j + 0), c10 = init(i + 1, j + 0),
          c20 = init(i + 2, j + 0), c30 = init(i + 3, j + 0);
        T c01 = init(i + 0, j + 1), c11 = init(i + 1, j + 1),
          c21 = init(i + 2, j + 1), c31 = init(i + 3, j + 1);
        T c02 = init(i + 0, j + 2), c12 = init(i + 1, j + 2),
          c22 = init(i + 2, j + 2), c32 = init(i + 3, j + 2);
        T c03 = init(i + 0, j + 3), c13 = init(i + 1, j + 3),
          c23 = init(i + 2, j + 3), c33 = init(i + 3, j + 3);
        for (int k = 0; k < depth; k++) {
          const T av0 = a0[k], av1 = a1[k], av2 = a2[k], av3 = a3[k];
          const T bv0 = b0[k];
          c00 += av0 * bv0;
          c10 += av1 * bv0;
          c20 += av2 * bv0;
          c30 += av3 * bv0;
          const T bv1 = b1[k];
          c01 += av0 * bv1;
          c11 += av1 * bv1;
          c21 += av2 * bv1;
          c31 += av3 * bv1;
          const T bv2 = b2[k];
          c02 += av0 * bv2;
          c12 += av1 * bv2;
          c22 += av2 * bv2;
          c32 += av3 * bv2;
          const T bv3 = b3[k];
          c03 += av0 * bv3;
          c13 += av1 * bv3;
          c23 += av2 * bv3;
          c33 += av3 * bv3;
        }
        store(i + 0, j + 0, c00);
        store(i + 1, j + 0, c10);
        store(i + 2, j + 0, c20);
        store(i + 3, j + 0, c30);
        store(i + 0, j + 1, c01);
        store(i + 1, j + 1, c11);
        store(i + 2, j + 1, c21);
        store(i + 3, j + 1, c31);
        store(i + 0, j + 2, c02);
        store(i + 1, j + 2, c12);
        store(i + 2, j + 2, c22);
        store(i + 3, j + 2, c32);
        store(i + 0, j + 3, c03);
        store(i + 1, j + 3, c13);
        store(i + 2, j + 3, c23);
        store(i + 3, j + 3, c33);
      }
      /* Diagonal 4 x 4 upper triangle (10 outputs in one pass). */
      const T* a0 = a_data + std::ptrdiff_t(j) * depth;
      const T* a1 = a0 + depth;
      const T* a2 = a1 + depth;
      const T* a3 = a2 + depth;
      T c00 = init(j + 0, j + 0);
      T c01 = init(j + 0, j + 1), c11 = init(j + 1, j + 1);
      T c02 = init(j + 0, j + 2), c12 = init(j + 1, j + 2),
        c22 = init(j + 2, j + 2);
      T c03 = init(j + 0, j + 3), c13 = init(j + 1, j + 3),
        c23 = init(j + 2, j + 3), c33 = init(j + 3, j + 3);
      if constexpr (Self) {
        for (int k = 0; k < depth; k++) {
          const T av0 = a0[k], av1 = a1[k], av2 = a2[k], av3 = a3[k];
          c00 += av0 * av0;
          c01 += av0 * av1;
          c11 += av1 * av1;
          c02 += av0 * av2;
          c12 += av1 * av2;
          c22 += av2 * av2;
          c03 += av0 * av3;
          c13 += av1 * av3;
          c23 += av2 * av3;
          c33 += av3 * av3;
        }
      } else {
        for (int k = 0; k < depth; k++) {
          const T av0 = a0[k], av1 = a1[k], av2 = a2[k], av3 = a3[k];
          const T bv0 = b0[k];
          c00 += av0 * bv0;
          const T bv1 = b1[k];
          c01 += av0 * bv1;
          c11 += av1 * bv1;
          const T bv2 = b2[k];
          c02 += av0 * bv2;
          c12 += av1 * bv2;
          c22 += av2 * bv2;
          const T bv3 = b3[k];
          c03 += av0 * bv3;
          c13 += av1 * bv3;
          c23 += av2 * bv3;
          c33 += av3 * bv3;
        }
      }
      store(j + 0, j + 0, c00);
      store(j + 0, j + 1, c01);
      store(j + 1, j + 1, c11);
      store(j + 0, j + 2, c02);
      store(j + 1, j + 2, c12);
      store(j + 2, j + 2, c22);
      store(j + 0, j + 3, c03);
      store(j + 1, j + 3, c13);
      store(j + 2, j + 3, c23);
      store(j + 3, j + 3, c33);
    }
  } else {
    for (; j + 2 <= M; j += 2) {
      const T* b0 = rhs_data + std::ptrdiff_t(j) * depth;
      const T* b1 = b0 + depth;
      int i = 0;
      for (; i + 4 <= j; i += 4) {
        const T* a0 = a_data + std::ptrdiff_t(i) * depth;
        const T* a1 = a0 + depth;
        const T* a2 = a1 + depth;
        const T* a3 = a2 + depth;
        T c00 = init(i + 0, j + 0), c10 = init(i + 1, j + 0),
          c20 = init(i + 2, j + 0), c30 = init(i + 3, j + 0);
        T c01 = init(i + 0, j + 1), c11 = init(i + 1, j + 1),
          c21 = init(i + 2, j + 1), c31 = init(i + 3, j + 1);
        for (int k = 0; k < depth; k++) {
          const T av0 = a0[k], av1 = a1[k], av2 = a2[k], av3 = a3[k];
          const T bv0 = b0[k];
          c00 += av0 * bv0;
          c10 += av1 * bv0;
          c20 += av2 * bv0;
          c30 += av3 * bv0;
          const T bv1 = b1[k];
          c01 += av0 * bv1;
          c11 += av1 * bv1;
          c21 += av2 * bv1;
          c31 += av3 * bv1;
        }
        store(i + 0, j + 0, c00);
        store(i + 1, j + 0, c10);
        store(i + 2, j + 0, c20);
        store(i + 3, j + 0, c30);
        store(i + 0, j + 1, c01);
        store(i + 1, j + 1, c11);
        store(i + 2, j + 1, c21);
        store(i + 3, j + 1, c31);
      }
      for (; i < j; i++) {
        const T* a0 = a_data + std::ptrdiff_t(i) * depth;
        T c0 = init(i, j + 0), c1 = init(i, j + 1);
        for (int k = 0; k < depth; k++) {
          const T av = a0[k];
          c0 += av * b0[k];
          c1 += av * b1[k];
        }
        store(i, j + 0, c0);
        store(i, j + 1, c1);
      }
      const T* a0 = a_data + std::ptrdiff_t(j) * depth;
      const T* a1 = a0 + depth;
      T c00 = init(j + 0, j + 0), c01 = init(j + 0, j + 1),
        c11 = init(j + 1, j + 1);
      if constexpr (Self) {
        for (int k = 0; k < depth; k++) {
          const T av0 = a0[k], av1 = a1[k];
          c00 += av0 * av0;
          c01 += av0 * av1;
          c11 += av1 * av1;
        }
      } else {
        for (int k = 0; k < depth; k++) {
          const T av0 = a0[k], av1 = a1[k];
          c00 += av0 * b0[k];
          const T bv1 = b1[k];
          c01 += av0 * bv1;
          c11 += av1 * bv1;
        }
      }
      store(j + 0, j + 0, c00);
      store(j + 0, j + 1, c01);
      store(j + 1, j + 1, c11);
    }
  }
  for (; j < M; j++) {
    const T* b0 = rhs_data + std::ptrdiff_t(j) * depth;
    int i = 0;
    for (; i + 4 <= j + 1; i += 4) {
      const T* a0 = a_data + std::ptrdiff_t(i) * depth;
      const T* a1 = a0 + depth;
      const T* a2 = a1 + depth;
      const T* a3 = a2 + depth;
      T c0 = init(i + 0, j), c1 = init(i + 1, j), c2 = init(i + 2, j),
        c3 = init(i + 3, j);
      for (int k = 0; k < depth; k++) {
        const T bv = b0[k];
        c0 += a0[k] * bv;
        c1 += a1[k] * bv;
        c2 += a2[k] * bv;
        c3 += a3[k] * bv;
      }
      store(i + 0, j, c0);
      store(i + 1, j, c1);
      store(i + 2, j, c2);
      store(i + 3, j, c3);
    }
    for (; i <= j; i++) {
      const T* a0 = a_data + std::ptrdiff_t(i) * depth;
      T c0 = init(i, j);
      if (Self && i == j) {
        for (int k = 0; k < depth; k++) {
          const T av = a0[k];
          c0 += av * av;
        }
      } else {
        for (int k = 0; k < depth; k++) {
          c0 += a0[k] * b0[k];
        }
      }
      store(i, j, c0);
    }
  }
}

template <class T, int K, int M, bool Accumulate, bool Mirror>
void matmul_tn_upper(const Matrix<T, K, M>& A, const Matrix<T, K, M>& B,
                     Matrix<T, M, M>& C) {
  matmul_tn_upper_raw<T, M, Accumulate, Mirror, false>(A.data(), B.data(), K,
                                                       C);
}

template <class T, int K, int M, bool Accumulate, bool Mirror>
void matmul_syrk_upper(const Matrix<T, K, M>& A, Matrix<T, M, M>& C) {
  matmul_tn_upper_raw<T, M, Accumulate, Mirror, true>(A.data(), A.data(), K, C);
}

template <class T, int K, int M, bool Accumulate>
void matvec_tn(const Matrix<T, K, M>& A, const Vector<T, K>& v,
               Vector<T, M>& out) {
  const T* a_data = A.data();
  const T* v_data = v.data();
  auto init = [&](int row) -> T {
    if constexpr (Accumulate) {
      return out(row);
    } else {
      (void)row;
      return T(0);
    }
  };
  int i = 0;
  for (; i + 4 <= M; i += 4) {
    const T* a0 = a_data + std::ptrdiff_t(i) * K;
    const T* a1 = a0 + K;
    const T* a2 = a1 + K;
    const T* a3 = a2 + K;
    T c0 = init(i + 0), c1 = init(i + 1), c2 = init(i + 2), c3 = init(i + 3);
    for (int k = 0; k < K; k++) {
      const T vk = v_data[k];
      c0 += a0[k] * vk;
      c1 += a1[k] * vk;
      c2 += a2[k] * vk;
      c3 += a3[k] * vk;
    }
    out(i + 0) = c0;
    out(i + 1) = c1;
    out(i + 2) = c2;
    out(i + 3) = c3;
  }
  for (; i < M; i++) {
    const T* a0 = a_data + std::ptrdiff_t(i) * K;
    T c0 = init(i);
    for (int k = 0; k < K; k++) {
      c0 += a0[k] * v_data[k];
    }
    out(i) = c0;
  }
}

}  // namespace detail

/*
Box-constrained Gauss-Newton iLQR with a feasible rollout.

A solve linearises the problem about the plan, runs one backward pass that
solves a box QP at each stage, and one forward pass with a line search on the
step length. With the default options that is the whole solve: one iteration
from the previous plan shifted by a stage, which is a real-time iteration.

    solver.reset(x0, u0)                    a first plan: the command u0 at
                                            every stage
    solver.advance(problem, 1)              shift the plan one stage, once per
                                            solve period
    result = solver.solve(problem, x, options) solver.policy() the plan's
    states, commands and gains

The pieces that matter, each learned from a failed flight or a review finding:

  - Analytic step and residual Jacobians. Finite differences belong in tests
    (Check.h).
  - The backward pass forms one triangle of each symmetric product. It is the
    largest single part of a solve on a Cortex-M7.
  - Bounds through a box QP at each stage. The gain is zero in the direction of
    a command held at a bound.
  - Regularisation starts afresh at every solve.
  - The line search accepts a step against both terms of the predicted decrease.
  - A solve stops when the predicted decrease is below what the type resolves,
    and at once when it is zero.
  - Each stage's Jacobians are kept for the iteration by default;
    Solver<Problem, N, Jacobians::PerStage> makes them in the backward pass
    instead, for a smaller workspace.
  - A solve whose rollout is not finite leaves the plan as it was.

Two things that belong to the application are worth stating here. First, the
plan comes into force one solve period after the solve starts, so solve from
the state predicted for that moment, not the state measured when it starts.
At periods longer than about 20 ms that prediction must follow the stored
gains as well as the plan's commands. Second, if a solve is not usable, the
plan in force flies on into its next stage and the next solve should start
from a reset.
*/
template <class Problem, int N = Problem::Stages,
          Jacobians Storage = Jacobians::Stored>
class Solver {
 public:
  using Traits = ProblemTraits<Problem>;
  using T = typename Traits::T;
  using State = typename Traits::State;
  using Control = typename Traits::Control;
  using Tangent = typename Traits::Tangent;
  using MatA = typename Traits::MatA;
  using MatB = typename Traits::MatB;
  using Gain = typename Traits::Gain;
  using MatU = typename Traits::MatU;
  using Workspace = NMPC::Workspace<Problem, N, Storage>;
  using Policy = NMPC::Policy<Problem, N>;

  enum {
    NX = Traits::NX,
    NU = Traits::NU,
    NR = Traits::NR,
    NT = Traits::NT,
    Stages = N
  };

  static_assert(detail::HasCostExpansion<Problem>::value || NR > 0,
                "A problem needs stage residuals or its own cost_expansion");

  explicit Solver(Workspace& workspace) : ws(workspace) {}

  /* A first plan: the command u0 at every stage from the state x0, with no
     gains. */
  void reset(const State& x0, const Control& u0) {
    for (int k = 0; k < N; k++) {
      ws.plan.x[k] = x0;
      ws.plan.u[k] = u0;
      ws.plan.K[k].setZero();
      ws.gain[k].setZero();
      ws.step[k].setZero();
    }
    ws.plan.x[N] = x0;
    ws.solved = false;
    invalidate_residuals();
  }

  /*
  Move the plan on by a number of whole stages, once per solve period. A stage
  that enters at the end takes the problem's tail_control with no gain where the
  problem has one, and repeats the last stage's command and gain where it does
  not. Only the commands and gains matter to the next solve, which starts with a
  rollout; the states are shifted so that the plan stays readable.
  */
  void advance(const Problem& problem, int stages) {
    stages = std::min(std::max(stages, 0), N);
    if (stages == 0) {
      return;
    }
    /* The last stage's command and gain, kept before the shift, which
       overwrites them when every stage moves. */
    const Control last_u = ws.plan.u[N - 1];
    const Gain last_K = ws.plan.K[N - 1];
    for (int k = 0; k + stages < N; k++) {
      ws.plan.x[k] = ws.plan.x[k + stages];
      ws.plan.u[k] = ws.plan.u[k + stages];
      ws.plan.K[k] = ws.plan.K[k + stages];
    }
    for (int k = N - stages; k < N; k++) {
      ws.plan.x[k] = ws.plan.x[N];
      if constexpr (detail::HasTailControl<Problem>::value) {
        problem.tail_control(k, ws.plan.u[k]);
        ws.plan.K[k].setZero();
      } else {
        (void)problem;
        ws.plan.u[k] = last_u;
        ws.plan.K[k] = last_K;
      }
    }
    invalidate_residuals();
  }

  /*
  For a solve period shorter than a stage: each stage's command moves that
  fraction of the way to the next stage's, and the states and gains stay. The
  next rollout makes the states again.
  */
  void advance_fraction(T fraction) {
    for (int k = 0; k + 1 < N; k++) {
      ws.plan.u[k] += fraction * (ws.plan.u[k + 1] - ws.plan.u[k]);
    }
    invalidate_residuals();
  }

  Result<T> solve(const Problem& problem, const State& x0,
                  const Options<T>& options) {
    Result<T> result;
    if constexpr (HasScaling) {
      const Tangent new_Dx = detail::state_scale(problem);
      const Control new_Du = detail::control_scale(problem);
      if (!scales.ready || new_Dx != scales.Dx || new_Du != scales.Du) {
        scales.Dx = new_Dx;
        scales.Du = new_Du;
        scales.inverse_Dx = new_Dx.cwiseInverse();
        scales.inverse_Du = new_Du.cwiseInverse();
        scale_products();
        scales.ready = true;
      }
    }
    for (int k = 0; k < N; k++) {
      problem.control_bounds(k, ws.lower[k], ws.upper[k]);
      for (int i = 0; i < NU; i++) {
        if (std::isnan(ws.lower[k](i)) || std::isnan(ws.upper[k](i))) {
          result.regularisation = options.regularisation_initial;
          return result;
        }
      }
    }
    regularisation = options.regularisation_initial;

    /* The previous plan's commands, rolled out from the new state. Nothing
       changes if that fails. */
    int bound_stages = 0;
    T cost = rollout(problem, x0, bound_stages);
    if (!std::isfinite(cost)) {
      result.regularisation = regularisation;
      return result;
    }
    T cost_scale = trial_cost_scale;
    accept();
    ws.solved = true;
    result.status = Status::IterationLimit;
    result.cost_before = cost;
    result.cost_after = cost;
    result.stages_on_bound = bound_stages;

    /* Options::out_of_time, asked before each backward pass and each trial;
       once it answers true, it stays so. */
    auto out_of_time = [&]() {
      if (!result.out_of_time && options.out_of_time &&
          options.out_of_time(options.time_context)) {
        result.out_of_time = true;
      }
      return result.out_of_time;
    };

    for (int iteration = 0; iteration < options.max_iterations; iteration++) {
      if (iteration > 0 && out_of_time()) {
        break;
      }
      result.iterations = iteration + 1;
      linearise(problem);

      bool accepted = false;
      bool converged = false;
      int gains_committed_retry = -1;
      /* The predicted decrease of the last pass whose step was refused. */
      T refused = std::numeric_limits<T>::quiet_NaN();
      for (int retry = 0;
           retry <= options.max_regularisation_retries && !accepted; retry++) {
        if (out_of_time()) {
          break;
        }
        T dV1 = T(0);
        T dV2 = T(0);
        result.backward_passes++;
        if (!backward(problem, options, dV1, dV2, result.box_iterations)) {
          raise_regularisation(options);
          continue;
        }
        const T predicted = -(dV1 + dV2);
        result.predicted_decrease = predicted;
        const T scale = detail::HasLinearCost<Problem>::value
                            ? std::max(std::abs(cost), cost_scale)
                            : std::abs(cost);
        const T resolution = options.precision_floor * scale;
        /*
        A step that the model says makes the plan worse, by more than the type
        resolves, or that is not finite, is not a solution: a stage QP whose
        pass budget ran out from a poor warm start can return one. Its gains are
        not used. The stage QPs start again from zero, from which they cannot
        end uphill, and the pass is repeated; a pass that is not finite, or that
        already started from zero, also raises the regularisation. If the
        retries run out the solve makes no progress.
        */
        if (!std::isfinite(predicted) || predicted < -resolution) {
          result.invalid_predictions++;
          bool had_warm_start = false;
          for (int k = 0; k < N; k++) {
            if (!ws.step[k].isZero(T(0))) {
              had_warm_start = true;
              ws.step[k].setZero();
            }
          }
          if (!std::isfinite(predicted) || !had_warm_start) {
            raise_regularisation(options);
          }
          continue;
        }
        /* Options::stop_unchanged_retries: the same step would be refused. */
        if (options.stop_unchanged_retries && std::isfinite(refused) &&
            std::abs(predicted - refused) <= T(0.01) * refused) {
          break;
        }
        if (predicted < T(0)) {
          /* Slightly uphill within resolution: do not commit gains or declare
             convergence. If every stage QP finished, start from zero with more
             regularisation so the retry does not repeat the same pass. */
          if (stage_qps_finished) {
            for (int k = 0; k < N; k++) {
              ws.step[k].setZero();
            }
            raise_regularisation(options);
          }
          continue;
        }
        /*
        Commit the first valid backward pass's gains (lowest regularisation) for
        NoProgress, and overwrite them only when a later retry is accepted or
        converges, so refused retries climbing the regularisation ladder do not
        replace good gains with heavily damped ones.
        */
        if (gains_committed_retry < 0) {
          commit_gains();
          gains_committed_retry = retry;
        }
        /*
        A predicted decrease of exactly zero (every stage's step is zero, as at
        an exact optimum of zero cost) is convergence whatever the floor: no
        step can be accepted, and retries and a line search would only spend
        time to report NoProgress. Below the floor is convergence too. Either is
        convergence only if every stage QP reached its solution: a zero step
        from a QP that ran out of passes says nothing about the plan.
        */
        if (stage_qps_finished &&
            (predicted == T(0) ||
             (options.precision_floor > T(0) && predicted < resolution))) {
          if (gains_committed_retry != retry) {
            commit_gains();
          }
          converged = true;
          break;
        }
        if (!(predicted > T(0))) {
          /* Nothing to gain from a line search. A repeated pass carries the
             stage QPs on from where they stopped. */
          continue;
        }
        T alpha = T(1);
        for (int trial = 0; trial < options.max_line_search;
             trial++, alpha *= T(0.5)) {
          if (out_of_time()) {
            break;
          }
          result.line_search_trials++;
          const T expected = -(alpha * dV1 + alpha * alpha * dV2);
          const T trial_cost = forward(problem, x0, alpha, bound_stages);
          if (!std::isfinite(trial_cost)) {
            continue;
          }
          result.finite_line_search_trials++;
          if (expected > T(0) &&
              (cost - trial_cost) > options.accept_ratio * expected) {
            if (gains_committed_retry != retry) {
              commit_gains();
              gains_committed_retry = retry;
            }
            accept();
            if (alpha == T(1)) {
              for (int k = 0; k < N; k++) {
                ws.step[k].setZero();
              }
            } else {
              const T remainder = T(1) - alpha;
              for (int k = 0; k < N; k++) {
                ws.step[k] *= remainder;
              }
            }
            cost = trial_cost;
            cost_scale = trial_cost_scale;
            result.stages_on_bound = bound_stages;
            accepted = true;
            break;
          }
          const T tolerance = options.absolute_cost_tolerance;
          if (tolerance > T(0) && std::isfinite(tolerance) &&
              stage_qps_finished && cost >= T(0) && cost <= tolerance &&
              trial_cost >= T(0) && trial_cost <= tolerance &&
              predicted <= tolerance) {
            if (gains_committed_retry != retry) {
              commit_gains();
            }
            converged = true;
            break;
          }
        }
        if (converged) {
          break;
        }
        if (accepted) {
          regularisation =
              std::max(regularisation / options.regularisation_factor,
                       options.regularisation_min);
        } else {
          refused = predicted;
          raise_regularisation(options);
        }
      }
      if (converged) {
        result.status = Status::Converged;
        break;
      }
      if (!accepted) {
        /* Out of time with an earlier iteration's step accepted: that plan
           stands, as at the iteration limit. */
        result.status = result.out_of_time && result.accepted_steps > 0
                            ? Status::IterationLimit
                            : Status::NoProgress;
        break;
      }
      result.accepted_steps++;
      result.cost_after = cost;
    }
    result.regularisation = regularisation;
    return result;
  }

  const Policy& policy() const { return ws.plan; }
  const Workspace& workspace() const { return ws; }

  /*
  The parts of a solve, public so that a benchmark can time each one. They work
  on the plan in the workspace with the bounds and scales of the last solve.
  */

  /* Roll the plan's commands, clamped to the bounds, out from x0 into the trial
     plan. Returns its cost. */
  T rollout(const Problem& problem, const State& x0, int& bound_stages) {
    bound_stages = 0;
    trial_cost_scale = T(0);
    if (!detail::finite<Problem>(x0)) {
      return std::numeric_limits<T>::quiet_NaN();
    }
    ws.trial_x[0] = x0;
    T cost = T(0);
    for (int k = 0; k < N; k++) {
      if (!ws.plan.u[k].allFinite()) {
        return std::numeric_limits<T>::quiet_NaN();
      }
      const Control u =
          ws.plan.u[k].cwiseMax(ws.lower[k]).cwiseMin(ws.upper[k]);
      ws.trial_u[k] = u;
      bound_stages += on_bound(k, u);
      cost += evaluate_stage_cost(problem, k, ws.trial_x[k], u);
      ws.trial_x[k + 1] = problem.step(k, ws.trial_x[k], u);
      if (!detail::finite<Problem>(ws.trial_x[k + 1])) {
        return std::numeric_limits<T>::quiet_NaN();
      }
    }
    const T terminal = evaluate_terminal_cost(problem, ws.trial_x[N]);
    return cost + terminal;
  }

  /* The step's Jacobians at every stage of the plan, normalised. With
     Jacobians::PerStage the backward pass makes them instead. */
  void linearise(const Problem& problem) {
    if constexpr (Storage == Jacobians::Stored) {
      for (int k = 0; k < N; k++) {
        linearise_stage(problem, k, ws.jacobians.A[k], ws.jacobians.B[k]);
      }
    } else {
      (void)problem;
    }
  }

  /* The step's Jacobians at stage k of the plan, normalised. */
  void linearise_stage(const Problem& problem, int k, MatA& A, MatB& B) const {
    problem.step_jacobian(k, ws.plan.x[k], ws.plan.u[k], A, B);
    if constexpr (HasScaling) {
      T* a = A.data();
      const T* sa = scales.scale_A.data();
      for (int i = 0; i < NX * NX; i++) {
        a[i] *= sa[i];
      }
      T* b = B.data();
      const T* sb = scales.scale_B.data();
      for (int i = 0; i < NX * NU; i++) {
        b[i] *= sb[i];
      }
    }
  }

  /*
  The stage's expansion carried back through its step: Qx += A' Vx, Qu += B'
  Vx, Qxx += A' Vxx A (one triangle), Qux += B' Vxx A and Quu += B' Vxx B.

  Kept out-of-line so its VA/VB temporaries do not overlap stage_expansion()'s
  Jacobian buffers on the call stack, and so GCC keeps the inner kernels
  inlined without exhausting backward()'s inlining budget.
  */
  NMPC_NOINLINE static void expand_through_step(const MatA& A, const MatB& B,
                                                const Tangent& Vx,
                                                const MatA& Vxx, Tangent& Qx,
                                                Control& Qu, MatA& Qxx,
                                                Gain& Qux, MatU& Quu) {
    MatA VA;
    MatB VB;
    /* Vxx is symmetric with both triangles filled, so Vxx * A == Vxx' * A. */
    detail::matmul_tn<T, NX, NX, NX, false>(Vxx, A, VA);
    detail::matmul_tn<T, NX, NX, NU, false>(Vxx, B, VB);
    detail::matvec_tn<T, NX, NX, true>(A, Vx, Qx);
    detail::matvec_tn<T, NX, NU, true>(B, Vx, Qu);
    detail::matmul_tn_upper<T, NX, NX, true, false>(A, VA, Qxx);
    detail::matmul_tn<T, NX, NU, NX, true>(B, VA, Qux);
    detail::matmul_tn_upper<T, NX, NU, true, true>(B, VB, Quu);
  }

  /*
  The backward pass, with one triangle of each symmetric product. It stores each
  stage's step and gain in the workspace, and returns false if a stage QP could
  not be factored. The gains become the plan's only when solve() commits them
  after a whole pass with a usable prediction. dV1 and dV2 are the linear and
  quadratic terms of the predicted change of cost for a full step.
  */
  bool backward(const Problem& problem, const Options<T>& options, T& dV1,
                T& dV2, int& box_iterations) {
    Tangent Vx;
    MatA Vxx;
    stage_qps_finished = true;
    terminal_expansion(problem, Vx, Vxx);
    for (int k = N - 1; k >= 0; k--) {
      Linearisation here;
      if constexpr (Storage == Jacobians::PerStage) {
        linearise_stage(problem, k, here.A, here.B);
      }
      const MatA& A = stage_A(here, k);
      const MatB& B = stage_B(here, k);
      Tangent Qx;
      Control Qu;
      MatA Qxx;
      Gain Qux;
      MatU Quu;
      stage_expansion(problem, k, Qx, Qu, Qxx, Qux, Quu);

      expand_through_step(A, B, Vx, Vxx, Qx, Qu, Qxx, Qux, Quu);

      MatU H = Quu;
      H.diagonal().array() += regularisation;
      Control lo, hi;
      if constexpr (HasScaling) {
        lo = (ws.lower[k] - ws.plan.u[k]).cwiseProduct(scales.inverse_Du);
        hi = (ws.upper[k] - ws.plan.u[k]).cwiseProduct(scales.inverse_Du);
      } else {
        lo = ws.lower[k] - ws.plan.u[k];
        hi = ws.upper[k] - ws.plan.u[k];
      }
      Control d = ws.step[k];
      Eigen::Array<bool, NU, 1> held;
      Eigen::LLT<MatU> factor;
      bool finished = false;
      const int passes = solve_box_qp<T, NU>(H, Qu, lo, hi, d, held, factor,
                                             options.max_box_iterations,
                                             options.box_tolerance, &finished);
      if (passes < 0) {
        return false;
      }
      stage_qps_finished = stage_qps_finished && finished;
      box_iterations += passes;

      int free_idx[NU];
      int n_free = 0;
      for (int i = 0; i < NU; i++) {
        if (!held(i)) {
          free_idx[n_free++] = i;
        }
      }

      if (n_free == 0) {
        if (!d.allFinite()) {
          return false;
        }
        ws.step[k] = d;
        ws.gain[k].setZero();
        const Control Quud(Quu * d);
        dV1 += d.dot(Qu);
        dV2 += T(0.5) * d.dot(Quud);
        Vx = Qx;
        detail::matvec_tn<T, NU, NX, true>(Qux, d, Vx);
        for (int j = 0; j < NX; j++) {
          Vxx(j, j) = Qxx(j, j);
          for (int i = 0; i < j; i++) {
            const T v = Qxx(i, j);
            Vxx(i, j) = v;
            Vxx(j, i) = v;
          }
        }
        continue;
      }

      /*
      The gain, solved against the stage QP's factor, blocked 4 columns at a
      time over only the free rows. A held command's row of the factor is the
      identity and its right-hand side is zero, so its gain is zero.
      */
      Gain K;
      {
        const MatU& L = factor.matrixLLT();
        T inv_diag[NU];
        for (int idx = 0; idx < n_free; idx++) {
          const int fi = free_idx[idx];
          inv_diag[idx] = T(1) / L(fi, fi);
        }
        if (n_free < NU) {
          K.setZero();
        }
        int j = 0;
        for (; j + 4 <= NX; j += 4) {
          T c0[NU], c1[NU], c2[NU], c3[NU];
          for (int idx = 0; idx < n_free; idx++) {
            const int fi = free_idx[idx];
            T v0 = -Qux(fi, j + 0);
            T v1 = -Qux(fi, j + 1);
            T v2 = -Qux(fi, j + 2);
            T v3 = -Qux(fi, j + 3);
            for (int m = 0; m < idx; m++) {
              const T l = L(fi, free_idx[m]);
              v0 -= l * c0[m];
              v1 -= l * c1[m];
              v2 -= l * c2[m];
              v3 -= l * c3[m];
            }
            const T inv = inv_diag[idx];
            c0[idx] = v0 * inv;
            c1[idx] = v1 * inv;
            c2[idx] = v2 * inv;
            c3[idx] = v3 * inv;
          }
          for (int idx = n_free - 1; idx >= 0; idx--) {
            const int fi = free_idx[idx];
            T v0 = c0[idx], v1 = c1[idx], v2 = c2[idx], v3 = c3[idx];
            for (int m = idx + 1; m < n_free; m++) {
              const T l = L(free_idx[m], fi);
              v0 -= l * c0[m];
              v1 -= l * c1[m];
              v2 -= l * c2[m];
              v3 -= l * c3[m];
            }
            const T inv = inv_diag[idx];
            c0[idx] = v0 * inv;
            c1[idx] = v1 * inv;
            c2[idx] = v2 * inv;
            c3[idx] = v3 * inv;
            K(fi, j + 0) = c0[idx];
            K(fi, j + 1) = c1[idx];
            K(fi, j + 2) = c2[idx];
            K(fi, j + 3) = c3[idx];
          }
        }
        for (; j < NX; j++) {
          T c0[NU];
          for (int idx = 0; idx < n_free; idx++) {
            const int fi = free_idx[idx];
            T v0 = -Qux(fi, j);
            for (int m = 0; m < idx; m++) {
              v0 -= L(fi, free_idx[m]) * c0[m];
            }
            c0[idx] = v0 * inv_diag[idx];
          }
          for (int idx = n_free - 1; idx >= 0; idx--) {
            const int fi = free_idx[idx];
            T v0 = c0[idx];
            for (int m = idx + 1; m < n_free; m++) {
              v0 -= L(free_idx[m], fi) * c0[m];
            }
            c0[idx] = v0 * inv_diag[idx];
            K(fi, j) = c0[idx];
          }
        }
      }
      if (!K.allFinite() || !d.allFinite()) {
        return false;
      }
      ws.step[k] = d;
      if constexpr (HasScaling) {
        T* g = ws.gain[k].data();
        const T* kd = K.data();
        const T* sg = scales.scale_gain.data();
        for (int i = 0; i < NU * NX; i++) {
          g[i] = kd[i] * sg[i];
        }
      } else {
        ws.gain[k] = K;
      }

      const Control Quud(Quu * d);
      dV1 += d.dot(Qu);
      dV2 += T(0.5) * d.dot(Quud);
      const Control t = Qu + Quud;
      Vx = Qx;
      detail::matvec_tn<T, NU, NX, true>(K, t, Vx);
      detail::matvec_tn<T, NU, NX, true>(Qux, d, Vx);
      Gain M;
      if (n_free == NU) {
        M = Qux;
        detail::matmul_tn<T, NU, NU, NX, true>(Quu, K, M);
        detail::matmul_tn_upper<T, NU, NX, true, false>(Qux, K, Qxx);
        detail::matmul_tn_upper<T, NU, NX, true, false>(K, M, Qxx);
      } else {
        /* Pack the n_free active rows in place into H, Qux, K, and M so no
           extra stack arrays are needed (j * n_free + r <= j * NU + free_idx[r]
           for all j >= 0, r < n_free). */
        T* quu_pack = H.data();
        for (int c = 0; c < n_free; c++) {
          const int fc = free_idx[c];
          for (int r = 0; r < n_free; r++) {
            quu_pack[std::ptrdiff_t(c) * n_free + r] = Quu(free_idx[r], fc);
          }
        }
        T* qux_pack = Qux.data();
        T* k_pack = K.data();
        T* m_pack = M.data();
        for (int j = 0; j < NX; j++) {
          const T* q_src = Qux.data() + std::ptrdiff_t(j) * NU;
          const T* k_src = K.data() + std::ptrdiff_t(j) * NU;
          T* qj = qux_pack + std::ptrdiff_t(j) * n_free;
          T* kj = k_pack + std::ptrdiff_t(j) * n_free;
          for (int r = 0; r < n_free; r++) {
            const int fr = free_idx[r];
            qj[r] = q_src[fr];
            kj[r] = k_src[fr];
          }
          T* mj = m_pack + std::ptrdiff_t(j) * n_free;
          for (int r = 0; r < n_free; r++) {
            T sum = qj[r];
            const T* quu_col = quu_pack + std::ptrdiff_t(r) * n_free;
            for (int c = 0; c < n_free; c++) {
              sum += quu_col[c] * kj[c];
            }
            mj[r] = sum;
          }
        }
        detail::matmul_tn_upper_raw<T, NX, true, false>(qux_pack, k_pack,
                                                        n_free, Qxx);
        detail::matmul_tn_upper_raw<T, NX, true, false>(k_pack, m_pack, n_free,
                                                        Qxx);
      }
      for (int j = 0; j < NX; j++) {
        Vxx(j, j) = Qxx(j, j);
        for (int i = 0; i < j; i++) {
          const T v = Qxx(i, j);
          Vxx(i, j) = v;
          Vxx(j, i) = v;
        }
      }
    }
    return true;
  }

  /* A trial plan from x0 with a step of length alpha and the last backward
     pass's gains. Returns its cost. */
  T forward(const Problem& problem, const State& x0, T alpha,
            int& bound_stages) {
    bound_stages = 0;
    trial_cost_scale = T(0);
    if (!detail::finite<Problem>(x0)) {
      return std::numeric_limits<T>::quiet_NaN();
    }
    ws.trial_x[0] = x0;
    T cost = T(0);
    for (int k = 0; k < N; k++) {
      const Tangent deviation =
          Problem::difference(ws.trial_x[k], ws.plan.x[k]);
      Control raw;
      if constexpr (HasScaling) {
        raw = ws.plan.u[k] + alpha * scales.Du.cwiseProduct(ws.step[k]) +
              ws.gain[k] * deviation;
      } else {
        raw = ws.plan.u[k] + alpha * ws.step[k] + ws.gain[k] * deviation;
      }
      if (!raw.allFinite()) {
        return std::numeric_limits<T>::quiet_NaN();
      }
      const Control u = raw.cwiseMax(ws.lower[k]).cwiseMin(ws.upper[k]);
      ws.trial_u[k] = u;
      bound_stages += on_bound(k, u);
      cost += evaluate_stage_cost(problem, k, ws.trial_x[k], u);
      ws.trial_x[k + 1] = problem.step(k, ws.trial_x[k], u);
      if (!detail::finite<Problem>(ws.trial_x[k + 1])) {
        return std::numeric_limits<T>::quiet_NaN();
      }
    }
    const T terminal = evaluate_terminal_cost(problem, ws.trial_x[N]);
    return cost + terminal;
  }

  /* The regularisation in force, in normalised units. */
  T regularisation = T(0);

  /* Whether every stage QP of the last backward pass reached its solution
     within its pass budget. */
  bool stage_qps_finished = false;

 private:
  static constexpr bool HasScaling = detail::HasStateScale<Problem>::value ||
                                     detail::HasControlScale<Problem>::value;
  static constexpr bool CacheStageResiduals =
      !detail::HasCostExpansion<Problem>::value && (NR > 0);
  static constexpr bool CacheTerminalResidual =
      !detail::HasTerminalExpansion<Problem>::value && (NT > 0);

  struct Empty {};
  struct Scales {
    Tangent Dx = Tangent::Ones();
    Tangent inverse_Dx = Tangent::Ones();
    Control Du = Control::Ones();
    Control inverse_Du = Control::Ones();
    /*
    The products of the scales that normalise the Jacobians, the cost
    expansion, and the feedback gain, made once per distinct set of scales:
    scale_A(i, j) is inverse_Dx(i) Dx(j), scale_gain(i, j) is Du(i)
    inverse_Dx(j), and so on.
    */
    MatA scale_A, scale_xx;
    MatB scale_B;
    Gain scale_ux, scale_gain;
    MatU scale_uu;
    bool ready = false;
  };
  using ScaleStore = typename std::conditional<HasScaling, Scales, Empty>::type;

  Workspace& ws;
  ScaleStore scales;
  T trial_cost_scale = T(0);

  void raise_regularisation(const Options<T>& options) {
    const T raised = regularisation > T(0)
                         ? regularisation * options.regularisation_factor
                         : options.regularisation_min;
    regularisation = std::min(std::max(raised, options.regularisation_min),
                              options.regularisation_max);
  }

  void scale_products() {
    if constexpr (HasScaling) {
      for (int j = 0; j < NX; j++) {
        for (int i = 0; i < NX; i++) {
          scales.scale_A(i, j) = scales.inverse_Dx(i) * scales.Dx(j);
          scales.scale_xx(i, j) = scales.Dx(i) * scales.Dx(j);
        }
        for (int i = 0; i < NU; i++) {
          scales.scale_ux(i, j) = scales.Du(i) * scales.Dx(j);
          scales.scale_gain(i, j) = scales.Du(i) * scales.inverse_Dx(j);
        }
      }
      for (int j = 0; j < NU; j++) {
        for (int i = 0; i < NX; i++) {
          scales.scale_B(i, j) = scales.inverse_Dx(i) * scales.Du(j);
        }
        for (int i = 0; i < NU; i++) {
          scales.scale_uu(i, j) = scales.Du(i) * scales.Du(j);
        }
      }
    }
  }

  T evaluate_stage_cost(const Problem& problem, int k, const State& x,
                        const Control& u) {
    if constexpr (CacheStageResiduals) {
      typename Traits::StageResidual& r = ws.stage_residuals.trial(k);
      problem.stage_residual(k, x, u, r);
      T cost = T(0.5) * r.squaredNorm();
      if constexpr (detail::HasLinearCost<Problem>::value) {
        trial_cost_scale += cost;
        const T linear = problem.linear_cost(k, x, u);
        cost += linear;
        trial_cost_scale += std::abs(linear);
      }
      return cost;
    } else if constexpr (detail::HasLinearCost<Problem>::value) {
      return detail::stage_cost(problem, k, x, u, trial_cost_scale);
    } else {
      return detail::stage_cost(problem, k, x, u);
    }
  }

  T evaluate_terminal_cost(const Problem& problem, const State& x) {
    if constexpr (CacheTerminalResidual) {
      typename Traits::TerminalResidual& r = ws.terminal_residual.trial();
      problem.terminal_residual(x, r);
      const T cost = T(0.5) * r.squaredNorm();
      if constexpr (detail::HasLinearCost<Problem>::value) {
        trial_cost_scale += cost;
      }
      return cost;
    } else {
      const T cost = detail::terminal_cost(problem, x);
      if constexpr (detail::HasLinearCost<Problem>::value) {
        trial_cost_scale += cost;
      }
      return cost;
    }
  }

  /* A stage's Jacobians, made in the backward pass, with Jacobians::PerStage;
     nothing with Jacobians::Stored. */
  struct Made {
    MatA A;
    MatB B;
  };
  using Linearisation =
      typename std::conditional<Storage == Jacobians::PerStage, Made,
                                Empty>::type;

  const MatA& stage_A(const Linearisation& here, int k) const {
    if constexpr (Storage == Jacobians::PerStage) {
      (void)k;
      return here.A;
    } else {
      (void)here;
      return ws.jacobians.A[k];
    }
  }
  const MatB& stage_B(const Linearisation& here, int k) const {
    if constexpr (Storage == Jacobians::PerStage) {
      (void)k;
      return here.B;
    } else {
      (void)here;
      return ws.jacobians.B[k];
    }
  }

  void invalidate_residuals() {
    ws.stage_residuals.invalidate();
    ws.terminal_residual.invalidate();
  }

  /* The last backward pass's gains become the plan's. */
  void commit_gains() {
    for (int k = 0; k < N; k++) {
      ws.plan.K[k] = ws.gain[k];
    }
  }

  void accept() {
    for (int k = 0; k < N; k++) {
      ws.plan.x[k] = ws.trial_x[k];
      ws.plan.u[k] = ws.trial_u[k];
    }
    ws.plan.x[N] = ws.trial_x[N];
    ws.stage_residuals.accept();
    ws.terminal_residual.accept();
  }

  int on_bound(int k, const Control& u) const {
    return ((u.array() <= ws.lower[k].array()) ||
            (u.array() >= ws.upper[k].array()))
                   .any()
               ? 1
               : 0;
  }

  /* The Gauss-Newton expansion of stage k's cost about the plan, normalised.
     Lxx holds its upper triangle. */
  void stage_expansion(const Problem& problem, int k, Tangent& lx, Control& lu,
                       MatA& Lxx, Gain& Lux, MatU& Luu) const {
    const State& x = ws.plan.x[k];
    const Control& u = ws.plan.u[k];
    if constexpr (detail::HasCostExpansion<Problem>::value) {
      problem.cost_expansion(k, x, u, lx, lu, Lxx, Lux, Luu);
      if constexpr (HasScaling) {
        lx = lx.cwiseProduct(scales.Dx);
        lu = lu.cwiseProduct(scales.Du);
        /* Only the upper triangle of Lxx is the problem's to fill, and read. */
        Lxx.template triangularView<Eigen::Upper>() =
            Lxx.cwiseProduct(scales.scale_xx);
        Lux = Lux.cwiseProduct(scales.scale_ux);
        Luu.template triangularView<Eigen::Upper>() =
            Luu.cwiseProduct(scales.scale_uu);
      }
    } else {
      typename Traits::StageResidual local_r;
      if (!ws.stage_residuals.valid) {
        problem.stage_residual(k, x, u, local_r);
      }
      const typename Traits::StageResidual& r =
          ws.stage_residuals.valid ? ws.stage_residuals.plan(k) : local_r;
      typename Traits::StageJx Jx;
      typename Traits::StageJu Ju;
      problem.residual_jacobians(k, x, u, Jx, Ju);
      if constexpr (HasScaling) {
        for (int j = 0; j < NX; j++) {
          Jx.col(j) *= scales.Dx(j);
        }
        for (int j = 0; j < NU; j++) {
          Ju.col(j) *= scales.Du(j);
        }
      }
      detail::matvec_tn<T, NR, NX, false>(Jx, r, lx);
      detail::matvec_tn<T, NR, NU, false>(Ju, r, lu);
      detail::matmul_syrk_upper<T, NR, NX, false, false>(Jx, Lxx);
      detail::matmul_tn<T, NR, NU, NX, false>(Ju, Jx, Lux);
      detail::matmul_syrk_upper<T, NR, NU, false, true>(Ju, Luu);
      if constexpr (detail::HasLinearCost<Problem>::value) {
        Tangent gx;
        Control gu;
        problem.linear_cost_gradient(k, x, u, gx, gu);
        if constexpr (HasScaling) {
          lx += gx.cwiseProduct(scales.Dx);
          lu += gu.cwiseProduct(scales.Du);
        } else {
          lx += gx;
          lu += gu;
        }
      }
    }
  }

  /* The terminal cost's expansion at the end of the plan, normalised, both
     triangles. */
  void terminal_expansion(const Problem& problem, Tangent& Vx,
                          MatA& Vxx) const {
    const State& x = ws.plan.x[N];
    if constexpr (detail::HasTerminalExpansion<Problem>::value) {
      problem.terminal_expansion(x, Vx, Vxx);
      if constexpr (HasScaling) {
        Vx = Vx.cwiseProduct(scales.Dx);
        for (int j = 0; j < NX; j++) {
          Vxx(j, j) *= scales.scale_xx(j, j);
          for (int i = 0; i < j; i++) {
            const T v = Vxx(i, j) * scales.scale_xx(i, j);
            Vxx(i, j) = v;
            Vxx(j, i) = v;
          }
        }
      } else {
        for (int j = 0; j < NX; j++) {
          for (int i = 0; i < j; i++) {
            Vxx(j, i) = Vxx(i, j);
          }
        }
      }
    } else if constexpr (NT > 0) {
      typename Traits::TerminalResidual local_r;
      if (!ws.terminal_residual.valid) {
        problem.terminal_residual(x, local_r);
      }
      const typename Traits::TerminalResidual& r =
          ws.terminal_residual.valid ? ws.terminal_residual.plan() : local_r;
      typename Traits::TerminalJx J;
      problem.terminal_jacobian(x, J);
      if constexpr (HasScaling) {
        for (int j = 0; j < NX; j++) {
          J.col(j) *= scales.Dx(j);
        }
      }
      detail::matvec_tn<T, NT, NX, false>(J, r, Vx);
      detail::matmul_syrk_upper<T, NT, NX, false, true>(J, Vxx);
    } else {
      (void)problem;
      Vx.setZero();
      Vxx.setZero();
    }
  }
};

}  // namespace NMPC

#undef NMPC_NOINLINE

#endif
