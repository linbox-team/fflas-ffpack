/*
 * Copyright (C) 2014 FFLAS-FFPACK group
 *
 * Written by Brice Boyer (briceboyer) <boyer.brice@gmail.com>
 *
 *
 * ========LICENCE========
 * This file is part of the library FFLAS-FFPACK.
 *
 * FFLAS-FFPACK is free software: you can redistribute it and/or modify
 * it under the terms of the  GNU Lesser General Public
 * License as published by the Free Software Foundation; either
 * version 2.1 of the License, or (at your option) any later version.
 *
 * This library is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 * Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public
 * License along with this library; if not, write to the Free Software
 * Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301  USA
 * ========LICENCE========
 *.
 */

#ifndef __FFLASFFPACK_fadd_H
#define __FFLASFFPACK_fadd_H

#include "fflas-ffpack/fflas/fflas_simd.h"
#ifdef __FFLASFFPACK_HAVE_SME
#include "fflas-ffpack/fflas/fflas_sme/fflas_sme.h"
#endif

namespace FFLAS {

    template<class T>
    struct support_simd_add  : public std::false_type {} ;

#ifdef __FFLASFFPACK_HAVE_SSE4_1_INSTRUCTIONS
    template<>
    struct support_simd_add<float> : public std::true_type {} ;
    template<>
    struct support_simd_add<double> : public std::true_type {} ;
#ifdef SIMD_INT // why? PK - 2019/12
    template<>
    struct support_simd_add<int32_t> : public std::true_type {} ;
    template<>
    struct support_simd_add<int64_t> : public std::true_type {} ;
#endif // SIMD_INT
#endif // __FFLASFFPACK_HAVE_SSE4_1_INSTRUCTIONS

    namespace details {

        /* Elementwise C = A + B or A - B over unit-stride vectors, written so that the
         * compiler vectorises them (NEON on Arm, where the SIMD layer above has no
         * kernels).  C either is A, is B, or overlaps neither: the cases fadd, faddin,
         * fsub and fsubin produce. */
        template <bool ADD, class E>
        inline void addsub_out (const size_t N, const E * __restrict A, const E * __restrict B, E * __restrict C)
        {
            if (ADD) for (size_t i = 0; i < N; i++) C[i] = A[i] + B[i];
            else     for (size_t i = 0; i < N; i++) C[i] = A[i] - B[i];
        }
        template <bool ADD, class E>
        inline void addsub_inA (const size_t N, E * __restrict C, const E * __restrict B)
        {
            if (ADD) for (size_t i = 0; i < N; i++) C[i] = C[i] + B[i];
            else     for (size_t i = 0; i < N; i++) C[i] = C[i] - B[i];
        }
        template <bool ADD, class E>
        inline void addsub_inB (const size_t N, const E * __restrict A, E * __restrict C)
        {
            if (ADD) for (size_t i = 0; i < N; i++) C[i] = A[i] + C[i];
            else     for (size_t i = 0; i < N; i++) C[i] = A[i] - C[i];
        }
        template <bool ADD, class E>
        inline void addsub_unit (const size_t N, const E * A, const E * B, E * C)
        {
            if (C == A)      addsub_inA<ADD> (N, C, B);
            else if (C == B) addsub_inB<ADD> (N, A, C);
            else             addsub_out<ADD> (N, A, B, C);
        }
        // only for machine numbers; false: the caller keeps its own loop
        template <bool ADD, class E>
        inline bool addsub_unit_if (const size_t N, const E * A, const E * B, E * C, std::true_type)
        {
            addsub_unit<ADD> (N, A, B, C);
            return true;
        }
        template <bool ADD, class CPtr, class Ptr>
        inline bool addsub_unit_if (const size_t, CPtr, CPtr, Ptr, std::false_type) { return false; }

    } // details

} // FFLAS

#include "fflas_fadd.inl"

#if defined(__APPLE__)
#include <dispatch/dispatch.h>
#include <sys/sysctl.h>
#endif
#ifdef __FFLASFFPACK_USE_OPENMP
#include <omp.h>
#endif
#include <cstdlib>

namespace FFLAS { namespace details {

    /* The rows of a matrix addition, split over threads (Apple platforms, Grand Central
     * Dispatch).  The Winograd recursion runs its additions between the products, while
     * the BLAS's threads are idle; on one core they reach about 70 to 125 GB/s, with
     * several close to the memory's 200.  A pass is split when it holds at least 1 MB and
     * twice as many rows as threads.  Threads: the performance cores, or
     * FFLAS_ADD_THREADS from the environment (1 switches it off).  Inside an OpenMP
     * parallel region, and on other platforms, the rows are done in order as before. */
    inline size_t fadd_threads ()
    {
#if defined(__APPLE__)
        static const size_t t = [] () {
            const char * e = std::getenv ("FFLAS_ADD_THREADS");
            if (e) { long v = std::atol (e); return (size_t) (v < 1 ? 1 : v); }
            int n = 0; size_t len = sizeof (n);
            if (sysctlbyname ("hw.perflevel0.physicalcpu", &n, &len, nullptr, 0) != 0 || n < 1) {
                len = sizeof (n);
                if (sysctlbyname ("hw.physicalcpu", &n, &len, nullptr, 0) != 0 || n < 1) n = 1;
            }
            return (size_t) n;
        } ();
        return t;
#else
        return 1;
#endif
    }

    template <class Rows>
    struct fadd_rows_ctx { size_t M, T; const Rows * rows; };

    template <class Rows>
    inline void fadd_rows_part (void * ctx, size_t t)
    {
        const fadd_rows_ctx<Rows> * c = (const fadd_rows_ctx<Rows> *) ctx;
        const size_t lo = c->M * t / c->T, hi = c->M * (t + 1) / c->T;
        if (lo < hi) (*c->rows) (lo, hi);
    }

    /* rows(r0, r1) does rows [r0, r1) of an M x N pass over elements of `esize` bytes */
    template <class Rows>
    inline void fadd_rows (const size_t M, const size_t N, const size_t esize, const Rows & rows)
    {
#if defined(__APPLE__)
        const size_t T = fadd_threads ();
        bool split = T > 1 && M >= 2 * T && M * N * esize >= ((size_t) 1 << 20);
#ifdef __FFLASFFPACK_USE_OPENMP
        split = split && !omp_in_parallel ();
#endif
        if (split) {
            fadd_rows_ctx<Rows> c { M, T, &rows };
            dispatch_apply_f (T, dispatch_get_global_queue (QOS_CLASS_USER_INTERACTIVE, 0), &c, fadd_rows_part<Rows>);
            return;
        }
#else
        (void) N; (void) esize;
#endif
        rows (0, M);
    }

} } // FFLAS::details

namespace FFLAS {

    /***************************/
    /*         LEVEL 1         */
    /***************************/

    template <class Field>
    void
    fadd (const Field & F,  const size_t N,
          typename Field::ConstElement_ptr A, const size_t inca,
          typename Field::ConstElement_ptr B, const size_t incb,
          typename Field::Element_ptr C, const size_t incc)
    {
        details::fadd<Field, true>(F,N,A,inca,B,incb,C,incc
                                   , typename FieldTraits<Field>::category() );
    }



    template <class Field>
    void
    faddin (const Field& F,  const size_t N,
            typename Field::ConstElement_ptr B, const size_t incb,
            typename Field::Element_ptr C, const size_t incc)
    {
        fadd(F,N,B,incb,C,incc,C,incc);
        return;
    }

    template <class Field>
    void
    fsub(const Field & F,  const size_t N,
         typename Field::ConstElement_ptr A, const size_t inca,
         typename Field::ConstElement_ptr B, const size_t incb,
         typename Field::Element_ptr C, const size_t incc)
    {

        details::fadd<Field, false>(F,N,A,inca,B,incb,C,incc
                                    , typename FieldTraits<Field>::category() );
    }



    template <class Field>
    void
    fsubin (const Field& F,  const size_t N,
            typename Field::ConstElement_ptr B, const size_t incb,
            typename Field::Element_ptr C, const size_t incc)
    {
        fsub(F,N,C,incc,B,incb,C,incc);
        return;
    }

    // C = A + a B
    template <class Field>
    void
    fadd (const Field& F, const size_t N,
          typename Field::ConstElement_ptr A, const size_t inca,
          const typename Field::Element alpha,
          typename Field::ConstElement_ptr B, const size_t incb,
          typename Field::Element_ptr C, const size_t incc)
    {
        if (C == A && inca == incc)
            return faxpy(F,N,alpha,B,incb,C,incc);
        if (F.isOne(alpha))
            return fadd(F,N,A,inca,B,incb,C,incc);
        if (F.isMOne(alpha)){
            return fsub(F,N,A,inca,B,incb,C,incc);
        }
        if (F.isZero(alpha))
            return fassign(F,N,A,inca,C,incc);

        if (inca == 1 && incb == 1 && incc == 1) {
            for (size_t i = 0 ; i < N ; ++i) {
                //!@todo optimise here
                F.mul(C[i],alpha,B[i]);
                F.addin(C[i],A[i]);
            }
            return;
        }

        typename Field::ConstElement_ptr Ai = A, Bi = B;
        typename Field::Element_ptr Ci = C;
        for (; Ai < A+N*inca; Ai+=inca, Bi+=incb, Ci+=incc) {
            F.mul(*Ci,alpha,*Bi);
            F.addin (*Ci, *Ai);
        }
    }


    /***************************/
    /*         LEVEL 2         */
    /***************************/


    template <class Field>
    void
    pfadd (const Field & F,  const size_t M, const size_t N,
           typename Field::ConstElement_ptr A, const size_t lda,
           typename Field::ConstElement_ptr B, const size_t ldb,
           typename Field::Element_ptr C, const size_t ldc, const size_t numths){
        SYNCH_GROUP(
                    FORBLOCK1D(iter, M, SPLITTER(numths),
                               size_t rowsize= iter.end()-iter.begin();
                               TASK(MODE(CONSTREFERENCE(F) READWRITE(C[iter.begin()*ldc]) READ(A[iter.begin()*lda], B[iter.begin()*ldb])),
                                    fadd(F, rowsize, N, A+iter.begin()*lda, lda, B+iter.begin()*ldb, ldb, C+iter.begin()*ldc, ldc);
                                   );
                              );
                   );
    }

    template <class Field>
    void
    pfsub (const Field & F,  const size_t M, const size_t N,
           typename Field::ConstElement_ptr A, const size_t lda,
           typename Field::ConstElement_ptr B, const size_t ldb,
           typename Field::Element_ptr C, const size_t ldc, const size_t numths){
        SYNCH_GROUP(
                    FORBLOCK1D(iter, M, SPLITTER(numths),
                               size_t rowsize= iter.end()-iter.begin();
                               TASK(MODE(CONSTREFERENCE(F) READWRITE(C[iter.begin()*ldc]) READ(A[iter.begin()*lda], B[iter.begin()*ldb])),
                                    fsub(F, rowsize, N, A+iter.begin()*lda, lda, B+iter.begin()*ldb, ldb, C+iter.begin()*ldc, ldc);
                                   );
                              );
                   );
    }


    template <class Field>
    void
    pfaddin (const Field& F, const size_t M, const size_t N,
             typename Field::ConstElement_ptr B, const size_t ldb,
             typename Field::Element_ptr C, const size_t ldc, size_t numths){

        SYNCH_GROUP(
                    FORBLOCK1D(iter, M, SPLITTER(numths),
                               size_t rowsize= iter.end()-iter.begin();
                               TASK(MODE(CONSTREFERENCE(F) READWRITE(C[iter.begin()*ldc]) READ(B[iter.begin()*ldb])),
                                    faddin(F, rowsize, N, B+iter.begin()*ldb, ldb, C+iter.begin()*ldc, ldc);
                                   );
                              );
                   );
    }

    template <class Field>
    void
    pfsubin (const Field& F, const size_t M, const size_t N,
             typename Field::ConstElement_ptr B, const size_t ldb,
             typename Field::Element_ptr C, const size_t ldc, size_t numths){
        SYNCH_GROUP(
                    FORBLOCK1D(iter, M, SPLITTER(numths),
                               size_t rowsize= iter.end()-iter.begin();
                               TASK(MODE(CONSTREFERENCE(F) READWRITE(C[iter.begin()*ldc]) READ(B[iter.begin()*ldb])),
                                    fsubin(F, rowsize, N, B+iter.begin()*ldb, ldb, C+iter.begin()*ldc, ldc);
                                   );
                              );
                   );
    }

    template <class Field>
    void
    fadd (const Field& F, const size_t M, const size_t N,
          typename Field::ConstElement_ptr A, const size_t lda,
          typename Field::ConstElement_ptr B, const size_t ldb,
          typename Field::Element_ptr C, const size_t ldc)
    {
        details::fadd_rows (M, N, sizeof (typename Field::Element), [&] (size_t r0, size_t r1) {
            if (N == lda && N == ldb && N == ldc)
                return fadd(F,(r1-r0)*N,A+r0*N,1,B+r0*N,1,C+r0*N,1);
            for (size_t r = r0; r < r1; r++)
                fadd(F,N,A+r*lda,1,B+r*ldb,1,C+r*ldc,1);
        });
    }

    template <class Field>
    void
    fsub (const Field& F, const size_t M, const size_t N,
          typename Field::ConstElement_ptr A, const size_t lda,
          typename Field::ConstElement_ptr B, const size_t ldb,
          typename Field::Element_ptr C, const size_t ldc)
    {
        details::fadd_rows (M, N, sizeof (typename Field::Element), [&] (size_t r0, size_t r1) {
            if (N == lda && N == ldb && N == ldc)
                return fsub(F,(r1-r0)*N,A+r0*N,1,B+r0*N,1,C+r0*N,1);
            for (size_t r = r0; r < r1; r++)
                fsub(F,N,A+r*lda,1,B+r*ldb,1,C+r*ldc,1);
        });
    }

    template <class Field>
    void
    faddin (const Field& F, const size_t M, const size_t N,
            typename Field::ConstElement_ptr B, const size_t ldb,
            typename Field::Element_ptr C, const size_t ldc)
    {
        details::fadd_rows (M, N, sizeof (typename Field::Element), [&] (size_t r0, size_t r1) {
            if (N == ldb && N == ldc)
                return faddin(F,(r1-r0)*N,B+r0*N,1,C+r0*N,1);
            for (size_t r = r0; r < r1; r++)
                faddin(F,N,B+r*ldb,1,C+r*ldc,1);
        });
    }

    template <class Field>
    void
    faddin (const Field& F,
            const FFLAS_UPLO uplo,
            const size_t N,
            typename Field::ConstElement_ptr B, const size_t ldb,
            typename Field::Element_ptr C, const size_t ldc)
    {
        const typename Field::Element  *Bi = B;
        typename Field::Element_ptr Ci = C;
        if (uplo == FflasUpper){
            for (size_t i=N; i>0; --i,  Bi+=ldb+1, Ci+=ldc+1)
                faddin(F,i,Bi,1,Ci,1);
        } else {
            for (size_t i=1; i <= N; ++i, Bi+=ldb, Ci+=ldc)
                faddin(F,i,Bi,1,Ci,1);
        }
    }


    template <class Field>
    void
    fsubin (const Field& F, const size_t M, const size_t N,
            typename Field::ConstElement_ptr B, const size_t ldb,
            typename Field::Element_ptr C, const size_t ldc)
    {
        details::fadd_rows (M, N, sizeof (typename Field::Element), [&] (size_t r0, size_t r1) {
            if (N == ldb && N == ldc)
                return fsubin(F,(r1-r0)*N,B+r0*N,1,C+r0*N,1);
            for (size_t r = r0; r < r1; r++)
                fsubin(F,N,B+r*ldb,1,C+r*ldc,1);
        });
    }


    // C = A + a B
    template <class Field>
    void
    fadd (const Field& F, const size_t M, const size_t N,
          typename Field::ConstElement_ptr A, const size_t lda,
          const typename Field::Element alpha,
          typename Field::ConstElement_ptr B, const size_t ldb,
          typename Field::Element_ptr C, const size_t ldc)
    {
        if (C == A && lda == ldc)
            return faxpy(F,M,N,alpha,B,ldb,C,ldc);
        if (F.isOne(alpha))
            return fadd(F,M,N,A,lda,B,ldb,C,ldc);
        if (F.isMOne(alpha))
            return fsub(F,M,N,A,lda,B,ldb,C,ldc);
        if (F.isZero(alpha))
            return fassign(F,M,N,A,lda,C,ldc);

        if (N == lda && N == ldb && N == ldc)
            return fadd(F,M*N,A,1,alpha,B,1,C,1);

        typename Field::ConstElement_ptr Ai = A, Bi = B;
        typename Field::Element_ptr Ci = C;
        for (; Ai < A+M*lda; Ai+=lda, Bi+=ldb, Ci+=ldc)
            for (size_t i=0; i<N; i++) {
                F.mul(Ci[i],alpha,Bi[i]);
                F.addin (Ci[i], Ai[i]);
            }
    }


} // FFLAS


#endif // __FFLASFFPACK_fadd_H

/* -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*- */
// vim:sts=4:sw=4:ts=4:et:sr:cino=>s,f0,{0,g0,(0,\:0,t0,+0,=s
