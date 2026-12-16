// rectangulation_enum.cpp
// Exact enumeration of combinatorially/topologically distinct rectangular
// dissections of a rectangle into n rectangles, both oriented (OEIS A181594
// with 4-valent '+' vertices allowed, and OEIS A342141 for trivalent/generic
// dissections) and unlabeled modulo the dihedral group D_4 via Burnside's lemma.
//
// Compile: g++ -O3 -std=c++17 rectangulation_enum.cpp -o rectangulation_enum
// Usage:   ./rectangulation_enum [max_n]   (default max_n = 10)

#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <string>
#include <unordered_set>
#include <vector>

using namespace std;

// Maximum vertices for n <= 12 is 2*n + 2 = 26.
static constexpr int MAX_V = 32;

struct Graph {
    uint8_t V = 0;
    // adj[v][0..3] = East, North, West, South (255 = absent)
    array<array<uint8_t, 4>, MAX_V> adj{};
};

static constexpr uint8_t NONE = 255;

// Canonical BFS signature from a chosen corner and direction permutation.
// Returns a compact string of length 4*V.
inline string canonical_bfs(const Graph& g, uint8_t start, const uint8_t dmap[4]) {
    uint8_t V = g.V;
    uint8_t vid[MAX_V];
    uint8_t order[MAX_V];
    memset(vid, NONE, V);
    vid[start] = 0;
    order[0] = start;
    uint8_t tail = 1;
    string sig(V * 4, '\0');
    for (uint8_t idx = 0; idx < tail; ++idx) {
        uint8_t u = order[idx];
        const auto& row = g.adj[u];
        for (int i = 0; i < 4; ++i) {
            uint8_t v = row[dmap[i]];
            if (v == NONE) {
                sig[idx * 4 + i] = static_cast<char>(NONE);
            } else {
                if (vid[v] == NONE) {
                    vid[v] = tail;
                    order[tail++] = v;
                }
                sig[idx * 4 + i] = static_cast<char>(vid[v]);
            }
        }
    }
    assert(tail == V);
    return sig;
}

inline void get_corners(const Graph& g, uint8_t& sw, uint8_t& se, uint8_t& ne, uint8_t& nw) {
    sw = se = ne = nw = NONE;
    for (uint8_t i = 0; i < g.V; ++i) {
        const auto& a = g.adj[i];
        if (a[2] == NONE && a[3] == NONE) sw = i;
        if (a[0] == NONE && a[3] == NONE) se = i;
        if (a[0] == NONE && a[1] == NONE) ne = i;
        if (a[2] == NONE && a[1] == NONE) nw = i;
    }
    assert(sw != NONE && se != NONE && ne != NONE && nw != NONE);
}

inline string oriented_sig(const Graph& g) {
    uint8_t sw, se, ne, nw;
    get_corners(g, sw, se, ne, nw);
    static constexpr uint8_t dmap[4] = {0, 1, 2, 3};
    return canonical_bfs(g, sw, dmap);
}

inline Graph anti_transpose(const Graph& g) {
    // Reflection across the NW-SE diagonal: E(0)<->S(3), N(1)<->W(2).
    // Preserves the SE corner.
    Graph res;
    res.V = g.V;
    for (uint8_t i = 0; i < g.V; ++i) {
        res.adj[i] = {g.adj[i][3], g.adj[i][2], g.adj[i][1], g.adj[i][0]};
    }
    return res;
}

// Generate all extensions obtained by inserting a new bottom-right rectangle B
// whose left edge rises from the bottom boundary to a horizontal segment
// (or to the top boundary).
void insert_right(const Graph& g, bool allow_cross, vector<Graph>& out) {
    uint8_t sw, se, ne, nw;
    get_corners(g, sw, se, ne, nw);
    uint8_t rb[MAX_V];
    int rb_len = 0;
    rb[rb_len++] = se;
    while (rb[rb_len - 1] != ne) {
        rb[rb_len] = g.adj[rb[rb_len - 1]][1];
        rb_len++;
    }

    for (int k = 1; k < rb_len; ++k) {
        uint8_t u = rb[k];
        if (u == ne) {
            Graph ng = g;
            uint8_t nse = ng.V, nne = ng.V + 1;
            ng.V += 2;
            ng.adj[nse] = {NONE, nne, se, NONE};
            ng.adj[nne] = {NONE, NONE, ne, nse};
            ng.adj[se][0] = nse;
            ng.adj[ne][0] = nne;
            out.push_back(ng);
        } else {
            uint8_t cur = u;
            while (g.adj[cur][2] != NONE) {
                uint8_t nxt = g.adj[cur][2];
                // 1. Generic T-junction insertion on edge (nxt --E--> cur)
                {
                    Graph ng = g;
                    uint8_t tl = ng.V, nse = ng.V + 1;
                    ng.V += 2;
                    ng.adj[tl]  = {cur, NONE, nxt, rb[k - 1]};
                    ng.adj[nse] = {NONE, u, se, NONE};
                    ng.adj[nxt][0] = tl;
                    ng.adj[cur][2] = tl;
                    ng.adj[rb[k - 1]][1] = tl;
                    ng.adj[se][0] = nse;
                    ng.adj[u][3]  = nse;
                    out.push_back(ng);
                }
                // 2. 4-valent '+' crossing insertion at existing T-from-above nxt
                if (allow_cross && g.adj[nxt][1] != NONE && g.adj[nxt][3] == NONE) {
                    Graph ng = g;
                    uint8_t nse = ng.V;
                    ng.V += 1;
                    ng.adj[nse] = {NONE, u, se, NONE};
                    ng.adj[nxt][3] = rb[k - 1];
                    ng.adj[rb[k - 1]][1] = nxt;
                    ng.adj[se][0] = nse;
                    ng.adj[u][3]  = nse;
                    out.push_back(ng);
                }
                if (g.adj[nxt][3] != NONE) break;
                cur = nxt;
            }
        }
    }
}

void accumulate_burnside(const Graph& g, array<uint64_t, 8>& fix) {
    static constexpr uint8_t dmaps[8][4] = {
        {0, 1, 2, 3}, // 0: identity
        {1, 2, 3, 0}, // 1: rot 90 CCW
        {2, 3, 0, 1}, // 2: rot 180
        {3, 0, 1, 2}, // 3: rot 270 CCW
        {2, 1, 0, 3}, // 4: flip horizontal
        {0, 3, 2, 1}, // 5: flip vertical
        {1, 0, 3, 2}, // 6: main diagonal reflection
        {3, 2, 1, 0}  // 7: anti-diagonal reflection
    };
    uint8_t sw, se, ne, nw;
    get_corners(g, sw, se, ne, nw);
    uint8_t starts[8] = {sw, se, ne, nw, se, nw, sw, ne};
    string id_s = canonical_bfs(g, starts[0], dmaps[0]);
    fix[0]++;
    for (int i = 1; i < 8; ++i) {
        if (canonical_bfs(g, starts[i], dmaps[i]) == id_s) fix[i]++;
    }
}

void run_enumeration(bool allow_cross, int max_n) {
    Graph init;
    init.V = 4;
    init.adj[0] = {1, 3, NONE, NONE}; // SW
    init.adj[1] = {NONE, 2, 0, NONE}; // SE
    init.adj[2] = {NONE, NONE, 3, 1}; // NE
    init.adj[3] = {2, NONE, NONE, 0}; // NW

    vector<Graph> cur = {init};
    cout << (allow_cross
             ? "=== ALL RECTANGULAR DISSECTIONS (+ crossings allowed, A181594 / D4) ==="
             : "=== GENERIC (TRIVALENT) RECTANGULAR DISSECTIONS (no +, A342141 / D4) ===")
         << "\n";
    cout << "n | Oriented | Fix(r90) | Fix(r180) | Fix(fH) | Fix(fD) | D4_orbits | Time(s)\n";

    auto t0 = chrono::steady_clock::now();
    for (int n = 1; n <= max_n; ++n) {
        auto tn = chrono::steady_clock::now();
        array<uint64_t, 8> fix{};

        if (n == 1) {
            accumulate_burnside(cur[0], fix);
        } else if (n < max_n) {
            // Need to store next level for further expansion
            vector<Graph> nxt;
            if (!allow_cross) {
                // Bijective generation for generic rectangulations (zero duplicates)
                nxt.reserve(cur.size() * 8);
                vector<Graph> tmp, tmp2;
                for (const auto& g : cur) {
                    tmp.clear();
                    insert_right(g, false, tmp);
                    tmp2.clear();
                    insert_right(anti_transpose(g), false, tmp2);
                    for (const auto& x : tmp2) tmp.push_back(anti_transpose(x));
                    for (auto& ng : tmp) {
                        accumulate_burnside(ng, fix);
                        nxt.push_back(ng);
                    }
                }
            } else {
                unordered_set<string> seen;
                seen.reserve(cur.size() * 9);
                nxt.reserve(cur.size() * 9);
                vector<Graph> tmp, tmp2;
                for (const auto& g : cur) {
                    tmp.clear();
                    insert_right(g, true, tmp);
                    tmp2.clear();
                    insert_right(anti_transpose(g), true, tmp2);
                    for (const auto& x : tmp2) tmp.push_back(anti_transpose(x));
                    for (auto& ng : tmp) {
                        string s = oriented_sig(ng);
                        if (seen.insert(move(s)).second) {
                            accumulate_burnside(ng, fix);
                            nxt.push_back(ng);
                        }
                    }
                }
            }
            cur = move(nxt);
        } else {
            // Final level: stream without storing Graph structs to save RAM
            if (!allow_cross) {
                vector<Graph> tmp, tmp2;
                for (const auto& g : cur) {
                    tmp.clear();
                    insert_right(g, false, tmp);
                    tmp2.clear();
                    insert_right(anti_transpose(g), false, tmp2);
                    for (const auto& x : tmp2) tmp.push_back(anti_transpose(x));
                    for (const auto& ng : tmp) {
                        accumulate_burnside(ng, fix);
                    }
                }
            } else {
                unordered_set<string> seen;
                seen.reserve(cur.size() * 9);
                vector<Graph> tmp, tmp2;
                for (const auto& g : cur) {
                    tmp.clear();
                    insert_right(g, true, tmp);
                    tmp2.clear();
                    insert_right(anti_transpose(g), true, tmp2);
                    for (const auto& x : tmp2) tmp.push_back(anti_transpose(x));
                    for (const auto& ng : tmp) {
                        string s = oriented_sig(ng);
                        if (seen.insert(move(s)).second) {
                            accumulate_burnside(ng, fix);
                        }
                    }
                }
            }
        }

        assert(fix[1] == fix[3]);
        assert(fix[4] == fix[5]);
        assert(fix[6] == fix[7]);
        uint64_t sum = 0;
        for (int i = 0; i < 8; ++i) sum += fix[i];
        assert(sum % 8 == 0);
        double dt = chrono::duration<double>(chrono::steady_clock::now() - tn).count();
        cout << n << " | " << fix[0] << " | " << fix[1] << " | " << fix[2]
             << " | " << fix[4] << " | " << fix[6] << " | " << (sum / 8)
             << " | " << dt << "\n" << flush;
    }
    double total_dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    cout << "Total time: " << total_dt << "s\n\n";
}

int main(int argc, char** argv) {
    int max_n = (argc > 1) ? stoi(argv[1]) : 10;
    run_enumeration(false, max_n);
    run_enumeration(true, max_n);
    return 0;
}
