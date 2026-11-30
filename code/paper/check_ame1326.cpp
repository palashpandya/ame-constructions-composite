// Exact check of the AME(13,26) state of the paper, built from its closed formula.
// Uses the cut criterion of Proposition 2: on every balanced cut, C_TA has full column rank,
// and every nonzero signed binary difference beta for which C_TA delta = -B_AT^T beta is soluble
// has a traced party j with sigma_j = 1 and c_j = 0.
// Build: g++ -std=c++17 -O2 check_ame1326.cpp -o check_ame1326
#include <cstdio>
#include <vector>
#include <set>
using namespace std;
const int q = 13, N = 13, k = 6;
int md(long x) { x %= q; return x < 0 ? x + q : x; }
int inv(int x) { int r = 1; for (int e = q - 2, b = md(x); e; e >>= 1, b = b * b % q) if (e & 1) r = r * b % q; return r; }

// Solve M delta = rhs over F_q (M is rows x cols, full column rank assumed checked separately).
// Returns false if insoluble, otherwise fills delta (unique solution).
bool solve(vector<vector<int>> M, vector<int> rhs, int cols, vector<int>& delta) {
    int rows = M.size(), r = 0; vector<int> piv;
    for (int c = 0; c < cols && r < rows; ++c) {
        int p = -1; for (int i = r; i < rows; ++i) if (M[i][c]) { p = i; break; }
        if (p < 0) continue;
        swap(M[p], M[r]); swap(rhs[p], rhs[r]);
        int iv = inv(M[r][c]);
        for (int j = 0; j < cols; ++j) M[r][j] = M[r][j] * iv % q;
        rhs[r] = rhs[r] * iv % q;
        for (int i = 0; i < rows; ++i) if (i != r && M[i][c]) {
            int f = M[i][c];
            for (int j = 0; j < cols; ++j) M[i][j] = md(M[i][j] - f * M[r][j]);
            rhs[i] = md(rhs[i] - f * rhs[r]);
        }
        piv.push_back(c); ++r;
    }
    for (int i = r; i < rows; ++i) if (rhs[i]) return false;
    delta.assign(cols, 0); for (int i = 0; i < r; ++i) delta[piv[i]] = rhs[i];
    return true;
}
int frank(vector<vector<int>> M, int cols) {
    int rows = M.size(), r = 0;
    for (int c = 0; c < cols && r < rows; ++c) {
        int p = -1; for (int i = r; i < rows; ++i) if (M[i][c]) { p = i; break; }
        if (p < 0) continue;
        swap(M[p], M[r]);
        int iv = inv(M[r][c]);
        for (int i = 0; i < rows; ++i) if (i != r && M[i][c]) { int f = M[i][c] * iv % q;
            for (int j = 0; j < cols; ++j) M[i][j] = md(M[i][j] - f * M[r][j]); }
        ++r;
    }
    return r;
}
int main() {
    set<int> Q; for (int x = 1; x < q; ++x) Q.insert(x * x % q);
    int G[N][N] = {}, C[N][N] = {}, B[N][N] = {};
    for (int a = 0; a < N; ++a) for (int b = 0; b < N; ++b) {
        if (a != b && Q.count(md(a - b))) G[a][b] = 1;                       // Paley sign graph
        if (Q.count(a) && !Q.count(b)) C[a][b] = C[b][a] = inv(md(a - b));   // Cauchy weights between Q and N
        if (!Q.count(b) && a != b) {                                           // coupling, Eq. (B)
            if (Q.count(a)) B[a][b] = md(3 * b * inv(md((a - b) * (a - b))));
            else if (a != 0) B[a][b] = md(9 * inv(md(a - b)));
            else B[a][b] = md(8 * inv(md(-b)));
        }
    }
    long cuts = 0, entries = 0, bad = 0;
    for (int mask = 0; mask < (1 << N); ++mask) {
        if (__builtin_popcount(mask) != k) continue;
        ++cuts; vector<int> A, T;
        for (int i = 0; i < N; ++i) (mask >> i & 1 ? A : T).push_back(i);
        vector<vector<int>> CTA(T.size(), vector<int>(k));
        for (size_t t = 0; t < T.size(); ++t) for (int a = 0; a < k; ++a) CTA[t][a] = C[T[t]][A[a]];
        if (frank(CTA, k) != k) { printf("C_TA rank deficient on cut %d\n", mask); ++bad; continue; }
        int pw = 1; for (int i = 0; i < k; ++i) pw *= 3;
        for (int code = 1; code < pw; ++code) {              // beta in {0,1,-1}^A, nonzero
            vector<int> beta(k); int c0 = code;
            for (int i = 0; i < k; ++i) { int d = c0 % 3; c0 /= 3; beta[i] = d == 2 ? -1 : d; }
            vector<int> rhs(T.size());
            for (size_t t = 0; t < T.size(); ++t) { long s = 0; for (int a = 0; a < k; ++a) s += (long)B[A[a]][T[t]] * beta[a]; rhs[t] = md(-s); }
            vector<int> delta;
            if (!solve(CTA, rhs, k, delta)) continue;           // q-level sum vanishes
            ++entries; bool ok = false;
            for (size_t t = 0; t < T.size() && !ok; ++t) {
                int sigma = 0; long c = 0;
                for (int a = 0; a < k; ++a) { sigma ^= G[T[t]][A[a]] & (beta[a] != 0); c += (long)B[T[t]][A[a]] * delta[a]; }
                if (sigma == 1 && md(c) == 0) ok = true;       // vanishing factor
            }
            if (!ok) ++bad;
        }
    }
    printf("AME(13,26) closed form: %ld balanced cuts, %ld entries surviving the q-level sum, %ld without a vanishing factor\n", cuts, entries, bad);
    printf("%s\n", bad ? "FAIL" : "PASS: the state is AME");
    return bad ? 1 : 0;
}
