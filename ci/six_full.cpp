// Enumerate all 2^20 labelled six-point hypergraphs directly.
#include <algorithm>
#include <bit>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
struct T {
    int a, b, c, m;
};
struct Q {
    int mask, r[2][4];
};
int main() {
    int K[6][6][6] = {};
    vector<T> ts;
    // Index the twenty triples of the six points.
    for (int a = 0; a < 6; a++)
        for (int b = a + 1; b < 6; b++)
            for (int c = b + 1; c < 6; c++) {
                int m = 1 << ts.size();
                ts.push_back(T{a, b, c, m});
                K[a][b][c] = K[a][c][b] = K[b][a][c] = K[b][c][a] = K[c][a][b] = K[c][b][a] =
                    m;
            }
    vector<Q> qs;
    for (int x = 0; x < 6; x++)
        for (int y = x + 1; y < 6; y++) {
            Q q = {};
            int i = 0;
            for (auto [a, b, c, m] : ts) {
                if (a == x || a == y || b == x || b == y || c == x || c == y)
                    continue;
                q.mask |= m;
                for (int j = 0; j < 2; j++) {
                    int d = j == 0 ? x : y;
                    q.r[j][i] = K[a][b][d] | K[a][c][d] | K[b][c][d];
                }
                i++;
            }
            qs.push_back(q);
        }
    using I = int64_t;
    I W[2][4][4][4][3] = {}, Z[5][5][3] = {};
    for (int h = 0; h < 2; h++)
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 4; j++)
                for (int k = 0; k < 4; k++)
                    for (auto &v : W[h][i][j][k])
                        if (!(cin >> v))
                            return 2;
    for (int i = 0; i < 5; i++)
        for (int j = 0; j < 5; j++)
            for (auto &v : Z[i][j])
                if (!(cin >> v))
                    return 2;
    I low[3] = {INT64_MAX, INT64_MAX, INT64_MAX};
    int witness[3] = {};
    // One bit per triple, in lexicographic order. A set bit marks a hole.
    for (int H = 0; H < (1 << 20); H++) {
        I s[3] = {};
        for (auto [a, b, c, m] : ts) {
            int r[3] = {}, t = 0;
            for (int d = 0; d < 6; d++)
                if (d != a && d != b && d != c) {
                    int mask = K[a][b][d] | K[a][c][d] | K[b][c][d];
                    r[t++] = popcount((unsigned)(mask & H));
                }
            auto v = W[!!(H & m)][r[0]][r[1]][r[2]];
            for (int j = 0; j < 3; j++)
                s[j] += v[j];
        }
        for (auto &q : qs)
            if (!(H & q.mask)) {
                int r[2] = {};
                for (int j = 0; j < 2; j++)
                    for (auto m : q.r[j])
                        r[j] += !(m & H);
                for (int j = 0; j < 3; j++)
                    s[j] += Z[r[0]][r[1]][j];
            }
        for (int a = 0; a < 3; a++)
            if (s[a] < low[a]) {
                low[a] = s[a];
                witness[a] = H;
            }
    }
    for (int a = 0; a < 3; a++)
        cout << low[a] << " " << witness[a] << "\n";
    return 0;
}
