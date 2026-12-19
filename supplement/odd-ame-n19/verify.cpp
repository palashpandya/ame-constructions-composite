#include <algorithm>
#include <array>
#include <bit>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
using namespace std;

constexpr int n = 19, k = 9, cuts = 92378;
using Matrix = array<array<int,20>,20>;

void require(bool ok, const char* message) {
    if (!ok) throw runtime_error(message);
}

struct Field {
    int q, add[17][17]{}, mul[17][17]{}, inv[17]{}, neg[17]{};

    explicit Field(int order) : q(order) {
        for (int i = 0; i < q; ++i) {
            for (int j = 0; j < q; ++j) {
                if (q == 4 || q == 8 || q == 16) {
                    add[i][j] = i ^ j;
                    int x = i;
                    for (int y = j; y; y >>= 1) {
                        if (y & 1) mul[i][j] ^= x;
                        x <<= 1;
                        if (x >= q) x ^= q + 3;  // t^h + t + 1
                    }
                } else if (q == 9) {
                    int a = i%3, b = i/3, c = j%3, d = j/3;
                    add[i][j] = (a+c)%3 + 3*((b+d)%3);
                    mul[i][j] = (a*c-b*d+6)%3 + 3*((a*d+b*c)%3);
                } else {
                    add[i][j] = (i+j)%q;
                    mul[i][j] = i*j%q;
                }
                if (!add[i][j]) neg[i] = j;
                if (mul[i][j] == 1) inv[i] = j;
            }
            require(!i || inv[i], "missing field inverse");
        }
    }

    // Pivot only in the first cols columns, carrying the remaining entries along.
    int reduce(Matrix& a, int rows, int cols, int width) const {
        int rank = 0;
        for (int j = 0; j < cols && rank < rows; ++j) {
            int i = rank;
            while (i < rows && !a[i][j]) ++i;
            if (i == rows) continue;
            swap(a[i], a[rank]);
            int scale = neg[inv[a[rank][j]]];
            for (int r = rank+1; r < rows; ++r) {
                if (!a[r][j]) continue;
                const auto& times = mul[mul[scale][a[r][j]]];
                for (int t = j; t < width; ++t)
                    a[r][t] = add[a[r][t]][times[a[rank][t]]];
            }
            ++rank;
        }
        return rank;
    }
};

struct Layer {
    int size = 1;
    vector<vector<int>> images;
};

void control16(const Field& f) {
    const int weights[] = {0,10,15,8,5,1,14,4,13,1};
    const int a[] = {0,1,2,3,4,7,11,12,16}, u[] = {13,9,6,9,13,1,5,5,1};
    Matrix block{};
    int row = 0;
    for (int t = 0; t < n; ++t) {
        if (find(a, a+k, t) != a+k) continue;
        int sum = 0;
        for (int j = 0; j < k; ++j) {
            int d = abs(t-a[j]);
            block[row][j] = weights[min(d,n-d)];
            sum = f.add[sum][f.mul[block[row][j]][u[j]]];
        }
        require(!sum, "control kernel");
        ++row;
    }
    require(f.reduce(block, row, k, k) == 8, "control rank");
    cout << "16-level negative control: rank 8 on {0,1,2,3,4,7,11,12,16}\n";
}

// The zero rows of the reduced cross block carry a basis image under L_A.
vector<int> frequencies(const Field& f, Matrix& a, int m, int size) {
    int rank = f.reduce(a, k, n-k, n-k+m);
    vector<int> values{0};
    for (int i = rank; i < k; ++i) {
        int len = values.size();
        require(len*f.q <= size, "kernel too large");
        for (int x = 1; x < f.q; ++x)
            for (int s = 0; s < len; ++s) {
                int label = 0, place = 1;
                for (int j = 0; j < m; ++j) {
                    int digit = values[s] / place % f.q;
                    label += place * f.add[digit][f.mul[x][a[i][n-k+j]]];
                    place *= f.q;
                }
                values.push_back(label);
            }
    }
    sort(values.begin(), values.end());
    require(adjacent_find(values.begin(), values.end()) == values.end(), "noninjective L_A");
    return values;
}

Layer check_layer(istream& in, int q, int m, ostream& defects) {
    int order, rows;
    require((in >> order >> rows) && order == q && rows == m, "layer header");
    Field f(q);
    Matrix g{}, l{};
    for (int i = 0; i < n+m; ++i)
        for (int j = 0; j < n; ++j) {
            int& x = i < n ? g[i][j] : l[i-n][j];
            require((in >> x) && 0 <= x && x < q, "field element");
        }
    const int weights[] = {0,13,12,15,14,8,9,7,1,0};
    for (int i = 0; i < n; ++i)
        for (int j = 0; j <= i; ++j) {
            require(g[i][j] == g[j][i] && (i != j || !g[i][j]), "graph symmetry or loop");
            if (q == 16) require(g[i][j] == weights[min(i-j,n-i+j)], "cyclic weights");
        }
    Matrix copy = l;
    require(f.reduce(copy, m, n, n) == m, "rank L");
    if (q == 16) control16(f);
    Layer layer;
    for (int i = 0; i < m; ++i) layer.size *= q;
    layer.images.reserve(cuts);
    for (unsigned mask = 0; mask < (1u << n); ++mask) {
        if (popcount(mask) != k) continue;
        int a[k], t[n-k], u = 0, v = 0;
        for (int i = 0; i < n; ++i) {
            if (mask >> i & 1) a[u++] = i;
            else t[v++] = i;
        }
        Matrix block{};
        for (int i = 0; i < k; ++i) {
            for (int j = 0; j < n-k; ++j) block[i][j] = g[a[i]][t[j]];
            for (int j = 0; j < m; ++j) block[i][n-k+j] = l[j][a[i]];
        }
        if (q == 7 || q == 8 || q == 9) {
            Matrix aug = block;
            for (int j = 0; j < n-k; ++j) aug[k][j] = l[0][t[j]];
            if (f.reduce(aug, k+1, n-k, n-k) < k+1) defects << q << ' ' << mask << '\n';
        }
        layer.images.push_back(frequencies(f, block, m, layer.size));
    }
    require(layer.images.size() == cuts, "cut count");
    cout << "q=" << q << " rank L=" << m << " seed rank=" << layer.size
         << " injective cuts=" << layer.images.size() << '\n';
    return layer;
}

int joint(const vector<const Layer*>& layers, int size) {
    vector<bool> seen(size);
    vector<int> labels;
    for (int i = 0; i < cuts; ++i) {
        labels.assign(1, 0);
        for (const Layer* layer : layers) {
            const auto& values = layer->images[i];
            int len = labels.size();
            for (int& x : labels) x *= layer->size;
            // The first frequency is zero; append the other translates.
            for (size_t j = 1; j < values.size(); ++j)
                for (int s = 0; s < len; ++s) labels.push_back(labels[s] + values[j]);
        }
        for (int x : labels) seen[x] = true;
    }
    return count(seen.begin(), seen.end(), true);
}

void joint_table(const map<int,Layer>& layers, ostream& out) {
    out << "r,product,joint\n";
    for (int a : {1,2,4,8,16})
        for (int b : {1,3,9})
            for (int c : {1,5})
                for (int d : {1,7}) {
                    int size = 1;
                    vector<const Layer*> chosen;
                    for (int q : {a,b,c,d}) if (q > 1) {
                        chosen.push_back(&layers.at(q));
                        size *= layers.at(q).size;
                    }
                    out << a*b*c*d << ',' << size << ',' << joint(chosen, size) << '\n';
                }
}

// Hontarenko and Życzkowski (S30), (S31), (S50): tau = c + d*theta, b = e + f*theta.
void parent(int q, int alpha, int c, int d, int e, int f) {
    Field field(q);
    auto mod = [q](int a) { return (a%q + q)%q; };
    require(mod(c*c-alpha*d*d) == alpha && mod(e*e-alpha*f*f) == 2, "parent norms");
    Matrix re{}, im{};
    for (int x = 0; x < q; ++x)
        for (int y = 0; y < q; ++y) {
            if (!x && !y) {
                re[x][y] = mod(-(e*e+alpha*f*f)*field.inv[2]);
                im[x][y] = mod(-e*f);
            } else if (!x || !y) {
                re[x][y] = e;
                im[x][y] = f;
            } else {
                int den = mod(alpha*x*x-y*y);
                require(den, "parent denominator");
                int scale = 2*y*field.inv[den];
                re[x][y] = mod(scale*(y+c*x));
                im[x][y] = mod(scale*d*x);
            }
        }
    for (int i = 0; i < q; ++i)
        for (int j = 0; j <= i; ++j) {
            int a = i == j, b = 0;
            for (int t = 0; t < q; ++t) {
                a += re[i][t]*re[j][t] - alpha*im[i][t]*im[j][t];
                b += im[i][t]*re[j][t] - re[i][t]*im[j][t];
            }
            require(!mod(a) && !mod(b), "parent Hermitian product");
        }

    Matrix X{}, Z{};
    int r = q-10, row = 0, left = 0;
    for (int x = 0; x < q; ++x) {
        bool pos = 1 <= x && x <= r, neg = x >= q-r;
        for (int theta : {0,1}) {
            if ((pos && !theta) || (neg && theta)) continue;
            if (!pos && !neg) (theta ? Z : X)[row][left] = 1;
            for (int y = 0; y < q; ++y) {
                X[row][20-q+y] = theta ? mod(alpha*im[x][y]) : re[x][y];
                Z[row][20-q+y] = theta ? re[x][y] : im[x][y];
            }
            ++row;
        }
        if (!pos && !neg) ++left;
    }
    require(row == 20 && left == 20-q, "shortening");
    for (int i = 0; i < 20; ++i)
        for (int j = 0; j < i; ++j) {
            int s = 0;
            for (int t = 0; t < 20; ++t) s += X[i][t]*Z[j][t] - Z[i][t]*X[j][t];
            require(!mod(s), "noncommuting generators");
        }
    int checked = 0;
    for (unsigned mask = 0; mask < (1u << 20); ++mask) {
        if (popcount(mask) != 10) continue;
        Matrix block;
        int col = 0;
        for (int j = 0; j < 20; ++j) if (mask >> j & 1) {
            for (int i = 0; i < 20; ++i) {
                block[i][col] = X[i][j];
                block[i][col+1] = Z[i][j];
            }
            col += 2;
        }
        require(field.reduce(block, 20, 20, 20) == 20, "parent restriction");
        ++checked;
    }
    require(checked == 184756, "parent cut count");
    cout << "AME(20," << q << "): " << checked << " restrictions of rank 20\n";
}

int main(int argc, char** argv) try {
    if (argc != 2) return 2;
    string dir = argv[1];
    ifstream input("graphs.txt");
    ofstream defects(dir + "/defects.txt"), table(dir + "/joint.csv");
    require(input && defects && table, "opening files");
    map<int,Layer> layers;
    for (auto [q,m] : {pair{2,7}, {3,5}, {4,3}, {5,1}, {7,1}, {8,1}, {9,1}, {16,0}})
        layers.emplace(q, check_layer(input, q, m, defects));
    require((input >> ws).eof(), "trailing graph data");
    cout << "AME(19,16): " << cuts << " cross blocks of rank 9\n";
    joint_table(layers, table);
    defects.close();
    table.close();
    require(defects && table, "writing tables");
    parent(11, 2, 1,4, 1,4);
    parent(13, 2, 0,5, 0,5);
    parent(17, 3, 0,4, 3,5);
} catch (const exception& e) {
    cerr << e.what() << '\n';
    return 1;
}
