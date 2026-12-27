#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

// General B-block circulant SA solver for 2-colorings of K_N (N = B*m <= 64) avoiding K_{S, T}
// in BOTH colors. Supports B = 2, 3, 4!
// Uses exact Z_m orbit reduction: every S-subset is equivalent to one whose minimum vertex
// is b*m for some block b in {0, ..., B-1}, with all other S-1 vertices in [b*m + 1, N - 1].
// Includes 1-bit and 2-bit flips in SA!

struct XorShift64 {
    uint64_t s;
    explicit XorShift64(uint64_t seed) : s(seed ? seed : 88172645463325252ULL) {}
    inline uint64_t next() {
        uint64_t x = s;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        return s = x;
    }
    inline uint32_t next_u32(uint32_t bound) { return static_cast<uint32_t>(next() % bound); }
    inline double next_double() { return static_cast<double>(next() >> 11) * (1.0 / 9007199254740992.0); }
};

static void build_bblock(int B, int m, const std::vector<uint8_t>& params, uint64_t adj[2][64]) {
    int N = B * m;
    int half = m / 2;
    uint64_t all_mask = (N == 64) ? ~0ULL : ((1ULL << N) - 1ULL);
    for (int i = 0; i < N; ++i) adj[0][i] = 0;

    int pos = 0;
    // Intra-block circulants (B blocks, each has `half` distances 1..half)
    for (int b = 0; b < B; ++b) {
        int off = b * m;
        for (int d = 1; d <= half; ++d) {
            if (params[pos++]) {
                for (int i = 0; i < m; ++i) {
                    int j = (i + d) % m;
                    adj[0][off + i] |= (1ULL << (off + j));
                    adj[0][off + j] |= (1ULL << (off + i));
                }
            }
        }
    }
    // Inter-block circulants (B*(B-1)/2 pairs, each has m distances 0..m-1)
    for (int b1 = 0; b1 < B; ++b1) {
        for (int b2 = b1 + 1; b2 < B; ++b2) {
            int off1 = b1 * m;
            int off2 = b2 * m;
            for (int d = 0; d < m; ++d) {
                if (params[pos++]) {
                    for (int i = 0; i < m; ++i) {
                        int j = (i + d) % m;
                        adj[0][off1 + i] |= (1ULL << (off2 + j));
                        adj[0][off2 + j] |= (1ULL << (off1 + i));
                    }
                }
            }
        }
    }
    for (int i = 0; i < N; ++i) {
        adj[1][i] = all_mask ^ adj[0][i] ^ (1ULL << i);
    }
}

static int64_t orbit_energy_color(int B, int m, int S, int T, const uint64_t* adj) {
    int N = B * m;
    int64_t e = 0;
    for (int blk = 0; blk < B; ++blk) {
        int first = blk * m;
        int start_b = first + 1;
        uint64_t af = adj[first];
        if (__builtin_popcountll(af) < T) continue;
        if (S == 3) {
            for (int b = start_b; b < N; ++b) {
                uint64_t m2 = af & adj[b];
                if (__builtin_popcountll(m2) < T) continue;
                for (int c = b + 1; c < N; ++c) {
                    int cnt = __builtin_popcountll(m2 & adj[c]);
                    if (cnt >= T) e += (cnt - (T - 1));
                }
            }
        } else if (S == 4) {
            for (int b = start_b; b < N; ++b) {
                uint64_t m2 = af & adj[b];
                if (__builtin_popcountll(m2) < T) continue;
                for (int c = b + 1; c < N; ++c) {
                    uint64_t m3 = m2 & adj[c];
                    if (__builtin_popcountll(m3) < T) continue;
                    for (int d = c + 1; d < N; ++d) {
                        int cnt = __builtin_popcountll(m3 & adj[d]);
                        if (cnt >= T) e += (cnt - (T - 1));
                    }
                }
            }
        } else if (S == 5) {
            for (int b = start_b; b < N; ++b) {
                uint64_t m2 = af & adj[b];
                if (__builtin_popcountll(m2) < T) continue;
                for (int c = b + 1; c < N; ++c) {
                    uint64_t m3 = m2 & adj[c];
                    if (__builtin_popcountll(m3) < T) continue;
                    for (int d = c + 1; d < N; ++d) {
                        uint64_t m4 = m3 & adj[d];
                        if (__builtin_popcountll(m4) < T) continue;
                        for (int f = d + 1; f < N; ++f) {
                            int cnt = __builtin_popcountll(m4 & adj[f]);
                            if (cnt >= T) e += (cnt - (T - 1));
                        }
                    }
                }
            }
        }
    }
    return e;
}

static std::atomic<bool> g_found{false};
static std::atomic<int64_t> g_best{1LL << 60};
static std::mutex g_mtx;

int main(int argc, char** argv) {
    if (argc < 6) {
        std::cerr << "Usage: " << argv[0] << " <B> <N> <S> <T> <seconds> [out_file] [threads]\n";
        return 1;
    }
    int B = std::atoi(argv[1]);
    int N = std::atoi(argv[2]);
    int S = std::atoi(argv[3]);
    int T = std::atoi(argv[4]);
    double seconds = std::atof(argv[5]);
    std::string out_file = (argc >= 7) ? argv[6] : "";
    int threads = (argc >= 8) ? std::atoi(argv[7]) : 16;

    if (N % B != 0 || N > 64) {
        std::cerr << "Requires N % B == 0 and N <= 64\n";
        return 1;
    }
    if (S < 3 || S > 5 || T < 1) {
        std::cerr << "Requires S in {3, 4, 5} and T >= 1\n";
        return 1;
    }
    int m = N / B;
    int half = m / 2;
    int P = B * half + (B * (B - 1) / 2) * m;

    std::cout << "Searching " << B << "-block circulant on K_" << N << " (m=" << m
              << ", params=" << P << ") avoiding K_{" << S << "," << T << "} ("
              << threads << " threads, " << seconds << "s)...\n";

    auto worker = [&](int tid) {
        XorShift64 rng(0x5555666677778888ULL ^ (static_cast<uint64_t>(tid + 1) * 0x9e3779b97f4a7c15ULL));
        std::vector<uint8_t> params(P);
        uint64_t adj[2][64];
        auto t0 = std::chrono::steady_clock::now();

        auto eval = [&](const std::vector<uint8_t>& p) -> int64_t {
            build_bblock(B, m, p, adj);
            return orbit_energy_color(B, m, S, T, adj[0]) + orbit_energy_color(B, m, S, T, adj[1]);
        };

        int restarts = 0;
        while (!g_found.load(std::memory_order_relaxed)) {
            if (std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() >= seconds) break;
            for (int i = 0; i < P; ++i) params[i] = static_cast<uint8_t>(rng.next() & 1ULL);
            int64_t cur = eval(params);
            restarts++;

            double temp = 20.0;
            for (int step = 0; step < 5000; ++step) {
                if ((step & 63) == 0) {
                    if (g_found.load(std::memory_order_relaxed)) break;
                    if (std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() >= seconds) break;
                }
                bool two_flip = ((rng.next() & 3ULL) == 0);
                int i1 = static_cast<int>(rng.next_u32(P));
                int i2 = two_flip ? static_cast<int>(rng.next_u32(P - 1)) : -1;
                if (two_flip && i2 >= i1) i2++;

                params[i1] ^= 1;
                if (two_flip) params[i2] ^= 1;

                int64_t nxt = eval(params);
                int64_t delta = nxt - cur;
                if (delta <= 0 || rng.next_double() < std::exp(-static_cast<double>(delta) / temp)) {
                    cur = nxt;
                    if (cur < g_best.load(std::memory_order_relaxed)) {
                        int64_t prev = g_best.load(std::memory_order_relaxed);
                        while (cur < prev && !g_best.compare_exchange_weak(prev, cur)) {}
                    }
                    if (cur == 0) {
                        bool expected = false;
                        if (g_found.compare_exchange_strong(expected, true)) {
                            std::lock_guard<std::mutex> lk(g_mtx);
                            std::cout << "[FOUND!] " << B << "-block circulant on K_" << N
                                      << " avoiding K_{" << S << "," << T << "} (thread " << tid
                                      << ", restart " << restarts << ")\n";
                            if (!out_file.empty()) {
                                build_bblock(B, m, params, adj);
                                std::ofstream ofs(out_file);
                                ofs << N << " " << S << " " << T << "\n";
                                for (int i = 0; i < N; ++i) {
                                    for (int j = 0; j < N; ++j) {
                                        int c = (i == j) ? 0 : (((adj[1][i] >> j) & 1ULL) ? 1 : 0);
                                        ofs << c << (j + 1 == N ? '\n' : ' ');
                                    }
                                }
                            }
                        }
                        return;
                    }
                } else {
                    params[i1] ^= 1;
                    if (two_flip) params[i2] ^= 1;
                }
                temp *= 0.996;
                if (temp < 0.15) temp = 0.15;
            }
        }
    };

    std::vector<std::thread> pool;
    for (int i = 0; i < threads; ++i) pool.emplace_back(worker, i);
    for (auto& th : pool) th.join();

    if (!g_found.load()) {
        std::cout << "Not found. Best orbit-energy = " << g_best.load() << "\n";
        return 1;
    }
    return 0;
}
