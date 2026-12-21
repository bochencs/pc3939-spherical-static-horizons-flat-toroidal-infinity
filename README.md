# PC-3939 | Verification guide

Can a static three-dimensional vacuum exterior with cosmological constant −3 have a spherical horizon and flat toroidal infinity? The construction answers yes.

## What to verify

1. Sections 1 and 2 construct the background, the approximate Einstein four-metric and its single end. In the time direction use period 8πm. In the collapsing spatial disk use period 4π/3.
2. Sections 3–5 solve the linearized equation on tensors fixed by the specified group. For each fixed m, Lee's Theorem C(c) and Proposition D apply with boundary dimension 3, shift 6, indicial radius 3/2 and weight 5/2. The proof needs an inverse only on the invariant subspace. Control as m tends to zero comes from the three limits, including Appendix A.
3. Section 6 solves the full equation and removes the DeTurck term. The smooth time action has a fixed two-sphere. The spatial quotient has that sphere as its boundary. The lapse is positive in the interior and has normal derivative 1/(4m) on the boundary.
4. Section 6 compares the spatial metric to the flat-torus end. The error is of order ρ to the power −5/2 through three intrinsic derivatives. The lapse differs from ρ by order ρ to the power −3/2 through one derivative. These rates suffice for the question and for Harvie and Wang's Definition 1.1.
5. Section 7 gives arbitrary flat tori and any positive integer number of spherical components by a cyclic cover and a quotient. For each chosen torus and count, all sufficiently large common surface gravities occur. There is no uniform threshold claim as these data vary.
6. Appendix B is a separate consequence in dimension four. It checks the relative fundamental group condition and identifies a boundary Killing field that cannot extend. The main construction is independent of the proposed extension principle. No claim of uniqueness within a fixed filling topology is needed.

## Exact calculations

Run these commands in the extracted directory with Python 3.12 and SymPy 1.14.0.

    python3 -B check_geometry.py
    python3 -B check_inner.py

The first script contracts the curvature tensor. It checks the soliton curvature operator, both model Einstein equations, the background static equations, polar normalizations, the degree-zero limit and the radial equation for the higher modes. The second computes the linearized Ricci tensor directly from the connection and tests five component identities. Both work offline. Compare the output with checks.txt.

## Analytic arguments

The scripts do not establish the convergence of the gluing process. In section 5 the time period can change on product regions because the coefficients are time independent. Keep the one-form dτ unchanged on local lifts. Test removability at the deleted circle in three transverse dimensions. In Appendix A use smoothness at the fixed sphere before applying the scalar maximum principle. The bounds −1 < ν < 0 serve both the puncture estimate and the Newton potential argument. In Appendix B a C² compactification with smooth boundary representative suffices for the cited collar theorem in dimension four.

## Files

PC3939.pdf includes the main proof, both appendices and references. PC3939.tex is the full mathematical source. Run pdflatex twice in a working copy to rebuild the document with TeX Live. SHA256SUMS records file hashes.
