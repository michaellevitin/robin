// Exact certificate for the three-dimensional Robin Polya counterexample.
// Build with c++ -O3 -std=c++17 robin_bcc.cpp -o robin_bcc
// Run ./robin_bcc
// Only the standard library is required. There are no floating-point operations.

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

using I = std::int64_t;
constexpr int N = 201, m = 25;
constexpr I scale = 100000000;
static_assert(scale % (4*m*m) == 0 && scale % 1000 == 0);

void require(bool ok, const char* reason) {
    if (!ok) {
        std::fprintf(stderr, "FAILED: %s\n", reason);
        std::exit(EXIT_FAILURE);
    }
}
struct Point { int x, y, z; };
int sq(int x) { return x*x; }
int norm2(Point p) { return sq(p.x) + sq(p.y) + sq(p.z); }

// 1000 times the Fourier coefficient at a-b. Both points belong to D_3.
int coeff(Point a, Point b) {
    constexpr int shell[] = {615,185,105,85,68,55};
    int j = norm2({a.x-b.x,a.y-b.y,a.z-b.z})/2;
    return j <= 5 ? shell[j] : 0;
}

// Only the lower triangles are used. K is independent of the quasimomentum.
I K[N][N], A[N][N], w[N], d[N];
I smallest = INT64_MAX;

// Eliminate the last row and column, always keeping a lower matrix
// in the quadratic-form order. All entries are in units of 1/scale.
void certify_positive() {
    for (int i=N-1; i>=0; --i) {
        const I pivot = A[i][i];
        require(pivot > 0, "nonpositive pivot");
        smallest = std::min(smallest,pivot);
        for (int j=0; j<i; ++j) {
            const I a = A[i][j];
            require(-3000000000LL <= a && a <= 3000000000LL, "multiplier range");
            for (int k=0; k<=j; ++k) {
                // A[i][k] was checked at j=k. The product is at most 9*10^18
                // in absolute value. Integer division truncates towards zero.
                const I b = A[j][k];
                require(-10000000000LL <= b && b <= 10000000000LL, "entry range");
                A[j][k] = b - a*A[i][k]/pivot;
            }
            A[j][j] -= i;  // i remaining columns, less than one unit per entry
        }
    }
}

int main() {
    std::vector<Point> low, high;
    for (int x=-8; x<=8; ++x) for (int y=-8; y<=8; ++y)
        for (int z=-8; z<=8; ++z) if ((x+y+z)%2 == 0) {
            Point p{x,y,z};
            (norm2(p)<=20 ? low : high).push_back(p);
        }
    require(low.size()==N, "size of low block");
    I total = 0;
    for (auto p : low) total += coeff(p,{0,0,0});
    require(total==7641, "Fourier mass");

    // High modes coupled to a low mode have all coordinates of modulus <=7.
    // Accumulate 10^6 B B^T and use the high-mode lower bound 59/10.
    for (auto p : high) {
        for (int i=0; i<N; ++i) d[i] = coeff(low[i],p);
        for (int i=0; i<N; ++i) if (d[i])
            for (int j=0; j<=i; ++j) K[i][j] += d[i]*d[j];
    }
    for (int i=0; i<N; ++i) for (int j=0; j<=i; ++j) {
        require(K[i][j] <= total*total, "tail product range");
        K[i][j] = -(K[i][j]*scale)/5900000 - (scale/1000)*coeff(low[i],low[j]);
        if (i==j) K[i][j] -= N;  // compensate for entrywise truncation
    }

    int cubes = 0, tests = 0;
    for (int x=0; x<m; ++x) for (int y=0; y<=x && x+y<m; ++y)
        for (int z=0; z<=y; ++z) {
            ++cubes;
            // Common rank-one term in this whole cube. w stores 10^4 u.
            for (int i=0; i<N; ++i) {
                const auto p = low[i];
                const I t = 10*m*m + norm2({2*m*p.x-2*x-1,
                                              2*m*p.y-2*y-1,
                                              2*m*p.z-2*z-1});
                w[i] = 120000LL*(4*m*m)*(4*m*m)/(t*t);
            }
            for (int a=x; a<=x+1; ++a) for (int b=y; b<=y+1; ++b)
                for (int c=z; c<=z+1; ++c) {
                    for (int i=0; i<N; ++i) {
                        const auto p = low[i];
                        for (int j=0; j<=i; ++j) A[i][j] = K[i][j] + w[i]*w[j];
                        const I s = norm2({m*p.x-a,m*p.y-b,m*p.z-c});
                        A[i][i] += (4*s-3)*(scale/(4*m*m));
                    }
                    certify_positive();
                    ++tests;
                }
        }
    require(cubes==819 && tests==6552, "mesh size");
    std::printf("PASS: %d cubes, %d vertex tests, minimum scaled pivot %lld.\n",
                cubes,tests,static_cast<long long>(smallest));
    return 0;
}
