// Real, Pair and MAX_WIDTH are supplied by the plan. The public data are
// doubles in both directions. Only the fine grid uses the chosen precision.
__device__ Real kernel(Real d, unsigned t, unsigned width, Real beta) {
    const Real z = (2 * (d + t) - width) / width;
    const Real radicand = 1 - z * z;
    return exp(beta * (sqrt(radicand > 0 ? radicand : (Real)0) - 1));
}

// Sorted point i corresponds to value order[i]. A spread adds into the
// periodic grid. A gather interpolates at the same point after the FFT.
extern "C" __global__ void points(Pair *grid, const double2 *input, double2 *output,
                                   const unsigned *ix, const unsigned *iy, const unsigned *order,
                                   const double *dx, const double *dy, unsigned count, unsigned nf,
                                   unsigned width, double beta, unsigned forward) {
    const unsigned i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= count) return;
    const unsigned j = order[i];
    Real x = 0, y = 0;
    if (!forward) {
        x = (Real)input[j].x;
        y = (Real)input[j].y;
    }
    Real wx[MAX_WIDTH];
    for (unsigned u = 0; u < width; ++u) wx[u] = kernel((Real)dx[i], u, width, (Real)beta);
    for (unsigned v = 0; v < width; ++v) {
        const Real wy = kernel((Real)dy[i], v, width, (Real)beta);
        const unsigned row = (iy[i] + v) % nf;
        for (unsigned u = 0; u < width; ++u) {
            Pair *cell = grid + (unsigned long long)row * nf + (ix[i] + u) % nf;
            const Real w = wx[u] * wy;
            if (forward) {
                x += w * cell->x;
                y += w * cell->y;
            } else {
                atomicAdd(&cell->x, w * x);
                atomicAdd(&cell->y, w * y);
            }
        }
    }
    if (forward) output[j] = make_double2(x, y);
}

// The real image is centered on floor(n/2). The other axis here is the
// unshifted FFT grid, with the zero frequency at the origin.
extern "C" __global__ void pixels(Pair *grid, const double2 *input, double2 *output,
                                   const double *correction, unsigned n, unsigned nf, unsigned forward) {
    const unsigned i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n*n) return;
    const unsigned x = i % n, y = i / n;
    const unsigned col = (x + nf - n / 2) % nf, row = (y + nf - n / 2) % nf;
    Pair *cell = grid + (unsigned long long)row * nf + col;
    const Real scale = (Real)(1.0 / (correction[x] * correction[y]));
    if (forward) {
        cell->x = (Real)input[i].x * scale;
        cell->y = 0;
    } else {
        output[i] = make_double2(cell->x * scale, 0);
    }
}
