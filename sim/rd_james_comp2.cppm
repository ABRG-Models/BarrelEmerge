module;

#ifdef COPYLEFT
/*
 *  This file is part of BarrelEmerge.
 *
 *  BarrelEmerge is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  BarrelEmerge is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with BarrelEmerge.  If not, see <https://www.gnu.org/licenses/>.
 */
#endif

/*
 * Competition method 2, which implements Eq. 40 in the lab notes (See
 * paper/supplementary/supp.tex; label eq:J_NM_with_comp)
 *
 * This file provides the class RD_James_comp2.
 *
 * This is the competition method which forms the basis of the results published in
 * "Modelling the Emergence of Whisker Barrels".
 *
 * Author: Seb James
 * Date: June 2019 - July 2020
 */

#include <vector>
#include <array>
#include <iostream>
#include <cmath>

export module be.rd_james_comp2;

export import be.rd_james;

export namespace be
{
    template <class F>
    class RD_James_comp2 : public RD_James<F>
    {
    public:
        /*!
         * Parameter which controls the strength of diffusion away from
         * axon branching of other TC types.
         */
        alignas(alignof(std::vector<F>))
        std::vector<F> epsilon;
        //! epsilon / (N-1)
        alignas(alignof(std::vector<F>))
        std::vector<F> epsilonOverNm1;

        /*!
         * \hat{a}_i. Recomputed for each new i, so doesn't need to be a
         * vector of vectors.
         */
        alignas(alignof(std::vector<F>))
        std::vector<F> ahat;

        /*!
         * This holds the two components of the gradient field of the
         * scalar value \hat{a}_i(x,t), which is the sum of the branching
         * densities of all axon types except i.
         */
        alignas(alignof(std::array<std::vector<F>, 2>))
        std::array<std::vector<F>, 2> grad_ahat;

        /*!
         * divergence of \hat{a}_i(x,t).
         */
        alignas(alignof(std::vector<F>))
        std::vector<F> div_ahat;

        /*!
         * \bar{a}_i - result of processing a_i through a sigmoid.
         */
        alignas(alignof(std::vector<F>))
        std::vector<F> abar;
        alignas(alignof(std::array<std::vector<F>, 2>))
        std::array<std::vector<F>, 2> grad_abar;

        /*!
         * Simple constructor; no arguments. Just calls base constructor
         */
        RD_James_comp2 (void)
            : RD_James<F>() {
        }

        /*!
         * Override allocate() and init(), and add a couple of extra
         * resizes.
         */
        virtual void allocate (void) {
            RD_James<F>::allocate();
            this->resize_vector_variable (this->ahat);
            this->resize_gradient_field (this->grad_ahat);
            this->resize_vector_variable (this->div_ahat);
            this->resize_vector_variable (this->abar);
            this->resize_gradient_field (this->grad_abar);
            // epsilon based competition
            this->resize_vector_param (this->epsilon, this->N);
            this->resize_vector_param (this->epsilonOverNm1, this->N);
        }
        virtual void init (void) {
            RD_James<F>::init();
            this->zero_vector_variable (this->ahat);
            this->zero_gradient_field (this->grad_ahat);
            this->zero_vector_variable (this->div_ahat);
            this->zero_vector_variable (this->abar);
            this->zero_gradient_field (this->grad_abar);

            // Set up the competition params
            if (this->N > 0) {
                for (unsigned int i = 0; i < this->N; ++i) {
                    this->epsilonOverNm1[i] = this->epsilon[i]/(this->N-1);
                }
            } else {
                this->zero_vector_param (this->epsilonOverNm1, this->N);
            }
        }

        /*
         * Computation methods
         */

        /*!
         * This is updated wrt rd_james.h as it has the additional terms
         *
         * Computes the "flux of axonal branches" term, J_i(x) (Eq 4)
         *
         * Inputs: this->g, fa (which is this->a[i] or a q in the RK
         * algorithm), this->D, i, the TC type.  Helper functions:
         * spacegrad2D().  Output: this->divJ
         *
         * Stable with dt = 0.0001;
         *
         * In the competition term, it's possible to set \bar{a} equal to either sigmoid
         * transfer function of {a} with SIGMOID_ROLLOFF_FOR_A (which maxes out at 2.0) or a
         * linear transfer function of {a} with a maximum of 2.0 with LINEAR_MAX. Do so when
         * compiling with, e.g. -DLINEAR_MAX. Initially, I thought a transfer function was
         * necessary, but it is not (though use of a transfer function does extend the range
         * of parameters for which this model is stable).
         */
        virtual void compute_divJ (std::vector<F>& fa, unsigned int i) {

            // Now prefer if constexpr, but icc doesn't like pragma omp inside an if constexpr.
#ifdef SIGMOID_ROLLOFF_FOR_A
            // Compute \bar{a}_i and its spatial gradient
            F h = 2.0; // height parameter for sigmoid
            F o = 5.0; // offset
            F s = 0.5; // sharpness
#pragma omp parallel for
            for (unsigned int hi=0; hi<this->nhex; ++hi) {
                this->abar[hi] = h / (1 - exp (o - s * fa[hi]));
            }
            this->spacegrad2D (this->abar, this->grad_abar);
#elif defined LINEAR_MAX
            F h = 2.0; // Max value for a
#pragma omp parallel for
            for (unsigned int hi=0; hi<this->nhex; ++hi) {
                this->abar[hi] = fa[hi] > h ? h : fa[hi];
            }
            this->spacegrad2D (this->abar, this->grad_abar);
#endif

            // Compute gradient of a_i(x), for use computing the third term, below.
            this->spacegrad2D (fa, this->grad_a[i]);

            // _Five_ terms to compute; see Eq. 17 in methods_notes.pdf. Copy comp3.
#pragma omp parallel for //schedule(static) // This was about 10% faster than schedule(dynamic,50).
            for (unsigned int hi=0; hi<this->nhex; ++hi) {

                // 1. The D Del^2 a_i term. Eq. 18.
                // 1a. Or D Del^2 Sum(a_i) (new)
                // Compute the sum around the neighbours
                F thesum = -6 * fa[hi];

                thesum += fa[(this->hg->d_n0[hi] != -1 ? this->hg->d_n0[hi] : hi)];
                thesum += fa[(this->hg->d_n1[hi] != -1 ? this->hg->d_n1[hi] : hi)];
                thesum += fa[(this->hg->d_n2[hi] != -1 ? this->hg->d_n2[hi] : hi)];
                thesum += fa[(this->hg->d_n3[hi] != -1 ? this->hg->d_n3[hi] : hi)];
                thesum += fa[(this->hg->d_n4[hi] != -1 ? this->hg->d_n4[hi] : hi)];
                thesum += fa[(this->hg->d_n5[hi] != -1 ? this->hg->d_n5[hi] : hi)];

                // Multiply sum by 2D/3d^2 to give term1
                F term1 = this->twoDover3dd * thesum;
                if (std::isnan(term1)) {
                    std::cerr << "term1 isnan" << std::endl;
                    std::cerr << "thesum is " << thesum << " fa[hi=" << hi << "] = " << fa[hi] << std::endl;
                    exit (21);
                }

                F term1_1 = F{0};
#if defined SIGMOID_ROLLOFF_FOR_A || defined LINEAR_MAX
                // Term 1.1 is epsilon/N-1 abar div(ahat)
                term1_1 = this->epsilonOverNm1[i] * abar[hi] * this->div_ahat[hi];
#else
                // Term 1.1 is epsilon/N-1 a div(ahat)
                term1_1 = this->epsilonOverNm1[i] * fa[hi] * this->div_ahat[hi];
#endif

                if (std::isnan(term1_1)) {
                    std::cerr << "term1_1 isnan" << std::endl;
                    std::cerr << "fa[hi="<<hi<<"] = " << fa[hi] << ", this->div_ahat[hi] = " << this->div_ahat[hi] << std::endl;
                    exit (21);
                }

                F term1_2 = F{0};
#if defined SIGMOID_ROLLOFF_FOR_A || defined LINEAR_MAX
                // Term 1.2 is F/N-1 grad(ahat) . grad(abar)
                term1_2 = this->epsilonOverNm1[i] * (this->grad_ahat[0][hi] * this->grad_abar[0][hi]
                                                     + this->grad_ahat[1][hi] * this->grad_abar[1][hi]);
#else
                // Term 1.2 is F/N-1 grad(ahat) . grad(a)
                term1_2 = this->epsilonOverNm1[i] * (this->grad_ahat[0][hi] * this->grad_a[i][0][hi]
                                                     + this->grad_ahat[1][hi] * this->grad_a[i][1][hi]);
#endif

                if (std::isnan(term1_2)) {
                    std::cerr << "term1_2 isnan at hi=" << hi << std::endl;
                    if (std::isnan(this->grad_ahat[0][hi])) {
                        std::cerr << "grad_ahat[0][hi] isnan\n";
                    }
                    if (std::isnan(this->grad_ahat[1][hi])) {
                        std::cerr << "grad_ahat[1][hi] isnan\n";
                    }
                    if (std::isnan(this->grad_abar[0][hi])) {
                        std::cerr << "grad_abar[0][hi] isnan; abar is " << this->abar[hi] << ", neighbouring abars: "
#if 0
                                  << "NE: " << (HAS_NE(hi) ? this->abar[NE(hi)] : -1)
                                  << ", NNE: " << (HAS_NNE(hi) ? this->abar[NNE(hi)] : -1)
                                  << ", NNW: " << (HAS_NNW(hi) ? this->abar[NNW(hi)] : -1)
                                  << ", NW: " << (HAS_NW(hi) ? this->abar[NW(hi)] : -1)
                                  << ", NSW: " << (HAS_NSW(hi) ? this->abar[NSW(hi)] : -1)
                                  << ", NSE: " << (HAS_NSE(hi) ? this->abar[NSE(hi)] : -1)
#endif
                                  << "\n";
                    }
                    if (std::isnan(this->grad_abar[1][hi])) {
                        std::cerr << "grad_abar[1][hi] isnan; abar is " << this->abar[hi] << "\n";
                    }
                    exit (21);
                }

                // 2. The (a div(g)) term.
                F term2 = 0.0;

                // 3. Third term is this->g . grad a_i. Should not contribute to J, as
                // g(x) decays towards boundary.
                F term3 = 0.0;

                for (unsigned int m =0 ; m < this->M; ++m) {
                    if (this->stepCount >= this->guidance_time_onset[m]) {
                        // g contributes to term2
                        term2 += fa[hi] * this->divg_over3d[m][i][hi];
                        // and to term3
                        term3 += this->g[m][i][0][hi] * this->grad_a[i][0][hi] + (this->g[m][i][1][hi] * this->grad_a[i][1][hi]);
                    }
                }

                // - term1_1/2 or + term1_1/2? It's + in the supp.tex
                this->divJ[i][hi] = term1 + term1_1 + term1_2 - term2 - term3;
            }
        }

        /*!
         * Compute divergence of \hat{a}_i
         */
        void compute_divahat (void) {
#pragma omp parallel for
            for (unsigned int hi=0; hi<this->nhex; ++hi) {
                F thesum = -6 * this->ahat[hi];

                thesum += this->ahat[(this->hg->d_n0[hi] != -1 ? this->hg->d_n0[hi] : hi)];
                thesum += this->ahat[(this->hg->d_n1[hi] != -1 ? this->hg->d_n1[hi] : hi)];
                thesum += this->ahat[(this->hg->d_n2[hi] != -1 ? this->hg->d_n2[hi] : hi)];
                thesum += this->ahat[(this->hg->d_n3[hi] != -1 ? this->hg->d_n3[hi] : hi)];
                thesum += this->ahat[(this->hg->d_n4[hi] != -1 ? this->hg->d_n4[hi] : hi)];
                thesum += this->ahat[(this->hg->d_n5[hi] != -1 ? this->hg->d_n5[hi] : hi)];

                this->div_ahat[hi] = this->twoover3dd * thesum;
                if (std::isnan(this->div_ahat[hi])) {
                    std::cerr << "div ahat isnan" << std::endl;
                    exit (3);
                }
            }
        }

        /*!
         * integrate_a has some additional code in.
         *
         * Compute the values of a, the branching density
         */
        virtual void integrate_a (void) {

            // 2. Do integration of a (RK in the 1D model). Involves computing axon
            // branching flux.

            // Pre-compute:
            // 1) The intermediate val alpha_c.
            for (unsigned int i=0; i<this->N; ++i) {
#pragma omp parallel for
                for (unsigned int h=0; h<this->nhex; ++h) {
                    this->alpha_c[i][h] = this->alpha[i] * this->c[i][h];
                }
            }

            // Runge-Kutta: No OMP here - there are only N(<10) loops, which isn't enough
            // to load the threads up.
            for (unsigned int i=0; i<this->N; ++i) {

                // --- START specific to comp2 method ---
                // Compute "the sum of all a_j for which j!=i"
                this->zero_vector_variable (this->ahat);
                for (unsigned int j=0; j<this->N; ++j) {
                    if (j==i) { continue; }
#pragma omp parallel for
                    for (unsigned int h=0; h<this->nhex; ++h) {
                        this->ahat[h] += this->a[j][h];
                    }
                }
                // 1.1 Compute divergence and gradient of ahat
                this->compute_divahat();
                this->spacegrad2D (this->ahat, this->grad_ahat);
                // --- END specific to comp2 method ---

                // Runge-Kutta integration for A
                std::vector<F> qq(this->nhex, 0.0);
                this->compute_divJ (this->a[i], i); // populates divJ[i]

                std::vector<F> k1(this->nhex, 0.0);
#pragma omp parallel for
                for (unsigned int h=0; h<this->nhex; ++h) {
                    k1[h] = this->divJ[i][h] - this->dc[i][h];
                    qq[h] = this->a[i][h] + k1[h] * this->halfdt;
                }

                std::vector<F> k2(this->nhex, 0.0);
                this->compute_divJ (qq, i);
#pragma omp parallel for
                for (unsigned int h=0; h<this->nhex; ++h) {
                    k2[h] = this->divJ[i][h] - this->dc[i][h];
                    qq[h] = this->a[i][h] + k2[h] * this->halfdt;
                }

                std::vector<F> k3(this->nhex, 0.0);
                this->compute_divJ (qq, i);
#pragma omp parallel for
                for (unsigned int h=0; h<this->nhex; ++h) {
                    k3[h] = this->divJ[i][h] - this->dc[i][h];
                    qq[h] = this->a[i][h] + k3[h] * this->dt;
                }

                std::vector<F> k4(this->nhex, 0.0);
                this->compute_divJ (qq, i);
#pragma omp parallel for
                for (unsigned int h=0; h<this->nhex; ++h) {
                    k4[h] = this->divJ[i][h] - this->dc[i][h];
                    this->a[i][h] += (k1[h] + 2.0 * (k2[h] + k3[h]) + k4[h]) * this->sixthdt;
                }
#if 0
                // Find max and min of this->a[i] and report when the max of maxes gets maxer...
                pair<F, F> mm = morph::MathAlgo::maxmin (this->a[i]);
#endif

#if 0
                // Do any necessary computation which involves summing a here
                this->sum_a_computation (i);

                // Now apply the transfer function
#pragma omp parallel for
                for (unsigned int h=0; h<this->nhex; ++h) {
                    this->a[i][h] = this->transfer_a (this->a[i][h], i);
                }
#endif
            }
        }

    }; // RD_James_comp2
} // namespace
