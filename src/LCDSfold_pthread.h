#pragma once

// Pthread implementation of the exact LinearCDSfold DP (LD and DN objectives).
//
// The serial code fills its tables column by column (outer loop on j) and
// stores every column in an unordered_map shared by all i. Here the same
// recurrences are rewritten to compute one cell (i, j) at a time, and the
// cells are filled by anti-diagonals k = j - i, k = 1 .. n-1:
//
//   * a cell (i, j) only reads cells of strictly smaller span, so all cells
//     of one anti-diagonal are independent and are computed in parallel;
//   * each output state has one writer, even when up to three workers share a cell;
//   * threads meet at a barrier before moving on to the next anti-diagonal.
//
// Besides the score every state carries, like in the serial code, the number
// of IRES/CDS cross pairs (cross), the position of the last pair (lpp) and the
// branch count of a multiloop (i3 of M1/M2/Multi).
//
// Included from LCDSfold.h (needs State, Manner, the energy functions, ...).

#include <pthread.h>
#ifdef __linux__
#include <sched.h>
#include <unistd.h>
#else
#include <condition_variable>
#include <mutex>
#endif
#include <time.h>
#include <atomic>
#include <memory>

#define CHUNK 6
#define PT_MAXC 6 // max number of candidate nucleotides at one position (see Base_table)

template<typename T>
class PthreadExactDP {
public:
    PthreadExactDP(AllTables<T>& alltables_, std::string& rna_seq, std::vector<int>& con_seq,
                   std::string& ami_seq, int ires_len_, bool is_DN, int nthreads_)
        : alltables(alltables_), n(rna_seq.size()), nthreads(std::max(1, nthreads_)), ires_len(ires_len_) {

        es = is_DN ? lambda : 1.0;                       // energy weight
        bool use_cai = is_DN ? (1 - lambda) != 0 : lambda != 0;

        // ---- per-position read-only lookup tables (replace the hash lookups of the serial code)
        cnt.resize(n); pre.resize(n + 1); nl.assign(n * PT_MAXC, 0); en.assign(n * PT_MAXC, 0);
        loc.assign(n * NOTON, -1); cai.assign(n * PT_MAXC, 0.0); leg.assign(n * PT_MAXC * PT_MAXC, 0);
        pre[0] = 0;
        for (int p = 0; p < n; ++p) {
            const std::vector<int>& list = Base_table.at(rna_seq[p]);
            cnt[p] = list.size();
            assert(cnt[p] <= PT_MAXC);
            pre[p + 1] = pre[p] + cnt[p];
            for (int a = 0; a < cnt[p]; ++a) {
                nl[p * PT_MAXC + a] = list[a];
                en[p * PT_MAXC + a] = EnrBASE(list[a]);
                loc[p * NOTON + list[a]] = a;
                if (use_cai && isLastNuc(p))
                    cai[p * PT_MAXC + a] = getCAI(ami_seq[p / 3], list[a], is_DN);
            }
        }
        for (int p = 0; p + 1 < n; ++p)
            for (int a = 0; a < cnt[p]; ++a)
                for (int b = 0; b < cnt[p + 1]; ++b)
                    leg[(p * PT_MAXC + a) * PT_MAXC + b] = IsLegal(con_seq, NL(p, a), NL(p + 1, b), p);

        // ---- tables
        alloc(tN); alloc(tC); alloc(tM1); alloc(tM2); alloc(tMulti);
        bufF.resize((size_t)cnt[0] * pre[n]);
        rowF.resize(n);
        for (int j = 0; j < n; ++j) rowF[j] = bufF.data() + (size_t)cnt[0] * pre[j];

        // span 0: N(j, j) and F(0, 0)
        for (int j = 0; j < n; ++j)
            for (int b = 0; b < cnt[j]; ++b)
                relax(cell(tN, j, j)[b * cnt[j] + b], CAI(j, b), -1, -1, -1, MANNER_NONEtoN, -1, 0);
        for (int a = 0; a < cnt[0]; ++a)
            relax(rowF[0][a * cnt[0] + a], 0, -1, -1, -1, MANNER_NONEtoF, -1, 0);

        // special hairpins were written to alltables.bestC by initialize_Special_HP_*()
        for (int j = 0; j < n; ++j)
            for (auto& item : alltables.bestC[j]) {
                int i, nuci, nucj;
                std::tie(i, nuci, nucj) = GetIndexTuple(item.first);
                int a = loc[i * NOTON + nuci], b = loc[j * NOTON + nucj];
                const State<T>& st = item.second;
                if (a >= 0 && b >= 0)
                    relax(cell(tC, i, j)[a * cnt[j] + b], st.score, st.index_1, st.index_2, st.index_3, st.MANNER, st.last_pair_pos, st.cross_pair_num);
            }
    }

    // Fill all tables, anti-diagonal by anti-diagonal.
    void run() {
        next.reset(new std::atomic<int>[n + 1]);
        for (int k = 0; k <= n; ++k) next[k] = 0;
        stats.assign(nthreads, ThreadStat());
        if (pt_stat) {
            for (int t = 0; t < nthreads; ++t) stats[t].diag_compute.assign(n, 0.0);
            diag_wall.assign(n, 0.0);
        }

#ifdef __linux__
        if (nthreads > 1) pthread_barrier_init(&barrier, NULL, nthreads);
#endif
        std::vector<pthread_t> threads(nthreads);
        std::vector<ThreadArg> args(nthreads);
        for (int t = 1; t < nthreads; ++t) {
            args[t].dp = this; args[t].tid = t;
            pthread_create(&threads[t], NULL, thread_entry, &args[t]);
        }
        worker(0); // the calling thread is worker 0
        for (int t = 1; t < nthreads; ++t) pthread_join(threads[t], NULL);
#ifdef __linux__
        if (nthreads > 1) pthread_barrier_destroy(&barrier);
#endif
    }

    // -pstat: one summary line, and optionally one CSV row per anti-diagonal.
    void report(double t_init, double t_run, double t_export) {
        double csum = 0, wsum = 0, cmax = 0;
        for (int t = 0; t < nthreads; ++t) {
            csum += stats[t].compute; wsum += stats[t].wait;
            cmax = std::max(cmax, stats[t].compute);
        }
        printf("[pstat] threads=%d n=%d sched=%s chunk=%d pin=%d init=%.6f run=%.6f export=%.6f "
               "compute_sum=%.6f wait_sum=%.6f compute_max=%.6f\n",
               nthreads, n, pt_sched ? "static" : "dynamic", pt_chunk, pt_pin,
               t_init, t_run, t_export, csum, wsum, cmax);
        if (!pt_diag_file.empty()) {
            std::ofstream out(pt_diag_file);
            out << "k,cells,wall,compute_sum" << std::endl;
            for (int k = 1; k < n; ++k) {
                double c = 0;
                for (int t = 0; t < nthreads; ++t) c += stats[t].diag_compute[k];
                out << k << "," << n - k << "," << std::setprecision(9) << diag_wall[k] << "," << c << std::endl;
            }
        }
    }

    // Copy every state back into the hash tables of the serial code. Needed by
    // the circular composition, which scans whole tables (serial, O(n^2)).
    void export_all() {
        for (int j = 0; j < n; ++j) {
            const int cj = cnt[j];
            for (int i = 0; i <= j; ++i)
                for (int a = 0; a < cnt[i]; ++a)
                    for (int b = 0; b < cj; ++b) {
                        const int e = a * cj + b, index = GetIndex(i, NL(i, a), NL(j, b));
                        const Cell& sn = cell(tN, i, j)[e];
                        if (has(sn)) {
                            alltables.bestN[j][index] = to_state(sn);
                            if (j - i + 1 <= SINGLE_MAX_LEN) alltables.bestS[j][j - i + 1][index] = to_S_state(sn);
                        }
                        if (has(cell(tC, i, j)[e]))     alltables.bestC[j][index] = to_state(cell(tC, i, j)[e]);
                        if (has(cell(tM1, i, j)[e]))    alltables.bestM1[j][index] = to_state(cell(tM1, i, j)[e]);
                        if (has(cell(tM2, i, j)[e]))    alltables.bestM2[j][index] = to_state(cell(tM2, i, j)[e]);
                        if (has(cell(tMulti, i, j)[e])) alltables.bestMulti[j][index] = to_state(cell(tMulti, i, j)[e]);
                    }
            for (int a = 0; a < cnt[0]; ++a)
                for (int b = 0; b < cj; ++b)
                    if (has(rowF[j][a * cj + b]))
                        alltables.bestF[j][GetIndex(0, NL(0, a), NL(j, b))] = to_state(rowF[j][a * cj + b]);
        }
    }

    // Copy only the states on the optimal path back into the hash tables of the
    // serial code; enough for the original BackTrack()/result_output().
    void export_path() {
        const int j = n - 1, c0 = cnt[0], cj = cnt[j];
        std::vector<Item> stk;
        for (int a = 0; a < c0; ++a)
            for (int b = 0; b < cj; ++b)
                if (has(rowF[j][a * cj + b]))
                    stk.push_back(Item{kF, j, GetIndex(0, NL(0, a), NL(j, b))});

        while (!stk.empty()) {
            Item it = stk.back(); stk.pop_back();
            int i, nuci, nucj, k, x, y;
            std::tie(i, nuci, nucj) = GetIndexTuple(it.index);
            const int jj = it.j;
            const int a = loc[i * NOTON + nuci], b = loc[jj * NOTON + nucj];
            Cell st;
            switch (it.kind) {
                case kN: case kS: st = cell(tN, i, jj)[a * cnt[jj] + b]; break;
                case kC:     st = cell(tC, i, jj)[a * cnt[jj] + b]; break;
                case kM1:    st = cell(tM1, i, jj)[a * cnt[jj] + b]; break;
                case kM2:    st = cell(tM2, i, jj)[a * cnt[jj] + b]; break;
                case kMulti: st = cell(tMulti, i, jj)[a * cnt[jj] + b]; break;
                case kF:     st = rowF[jj][a * cnt[jj] + b]; break;
            }
            assert(has(st));
            switch (it.kind) {
                case kN:     alltables.bestN[jj][it.index] = to_state(st); break;
                case kS:     alltables.bestS[jj][jj - i + 1][it.index] = to_S_state(st); break;
                case kC:     alltables.bestC[jj][it.index] = to_state(st); break;
                case kM1:    alltables.bestM1[jj][it.index] = to_state(st); break;
                case kM2:    alltables.bestM2[jj][it.index] = to_state(st); break;
                case kMulti: alltables.bestMulti[jj][it.index] = to_state(st); break;
                case kF:     alltables.bestF[jj][it.index] = to_state(st); break;
            }
            switch (st.m) {
                case MANNER_NONEtoN: case MANNER_NONEtoF: case MANNER_S_HP:
                    break;
                case MANNER_N_EtoN:
                    stk.push_back(Item{it.kind, jj - 1, st.i1}); break;
                case MANNER_NtoC:
                    stk.push_back(Item{kN, jj - 1, st.i1}); break;
                case MANNER_CtoC:
                    stk.push_back(Item{kC, jj - 1, st.i1}); break;
                case MANNER_S_CtoC:
                    std::tie(k, x, y) = GetIndexTuple(st.i2);
                    stk.push_back(Item{kS, k - 1, st.i1});
                    stk.push_back(Item{kC, jj - 1, st.i2}); break;
                case MANNER_C_StoC:
                    std::tie(k, x, y) = GetIndexTuple(st.i2);
                    stk.push_back(Item{kC, k - 1, st.i1});
                    stk.push_back(Item{kS, jj - 1, st.i2}); break;
                case MANNER_S_C_StoC:
                    std::tie(k, x, y) = GetIndexTuple(st.i3);
                    stk.push_back(Item{kS, jj - 1, st.i3});
                    stk.push_back(Item{kC, k - 1, st.i2});
                    std::tie(k, x, y) = GetIndexTuple(st.i2);
                    stk.push_back(Item{kS, k - 1, st.i1}); break;
                case MANNER_MultitoC:
                    stk.push_back(Item{kMulti, jj - 1, st.i1}); break;
                case MANNER_CtoM1:
                    stk.push_back(Item{kC, jj, st.i1}); break;
                case MANNER_M1_CtoM2:
                    std::tie(k, x, y) = GetIndexTuple(st.i2);
                    stk.push_back(Item{kM1, k - 1, st.i1});
                    stk.push_back(Item{kC, jj, st.i2}); break;
                case MANNER_M1_EtoM1:
                    stk.push_back(Item{kM1, jj - 1, st.i1}); break;
                case MANNER_M2toM1: case MANNER_M2toMulti:
                    stk.push_back(Item{kM2, jj, st.i1}); break;
                case MANNER_S_M2toMulti:
                    std::tie(k, x, y) = GetIndexTuple(st.i2);
                    stk.push_back(Item{kS, k - 1, st.i1});
                    stk.push_back(Item{kM2, jj, st.i2}); break;
                case MANNER_Multi_EtoMulti:
                    stk.push_back(Item{kMulti, jj - 1, st.i1}); break;
                case MANNER_F_EtoF:
                    stk.push_back(Item{kF, jj - 1, st.i1}); break;
                case MANNER_CtoF:
                    stk.push_back(Item{kC, jj, st.i1}); break;
                case MANNER_F_CtoF:
                    std::tie(k, x, y) = GetIndexTuple(st.i2);
                    stk.push_back(Item{kF, k - 1, st.i1});
                    stk.push_back(Item{kC, jj, st.i2}); break;
                default:
                    std::cout << "Something error" << std::endl;
            }
        }
    }

private:
    // A triangular table: row[j] holds the cells (0, j) .. (j, j) back to back,
    // cell (i, j) is a cnt[i] x cnt[j] block of states indexed [a * cnt[j] + b].
    // Compact state (State<T> of the serial code is much larger).
    struct Cell {
        T score;
        int i1, i2, i3;   // back pointers (same encoding as State::index_1..3)
        int lpp;          // last_pair_pos
        int cross;        // cross_pair_num
        Manner m;         // NONE: no state
        Cell() : score(0), i1(-1), i2(-1), i3(-1), lpp(-1), cross(0), m(NONE) {}
    };
    struct Table {
        std::vector<Cell> buf;
        std::vector<Cell*> row;
    };
    enum Kind { kN, kS, kC, kM1, kM2, kMulti, kF };
    struct Item { Kind kind; int j; int index; };
    struct ThreadArg { PthreadExactDP* dp; int tid; };
    struct ThreadStat {               // -pstat timers, one cache line per thread
        double compute, wait;
        std::vector<double> diag_compute;
        char pad[64];
        ThreadStat() : compute(0), wait(0) {}
    };
    std::vector<ThreadStat> stats;
    std::vector<double> diag_wall;    // wall time of every anti-diagonal (written by thread 0)

    static inline double now() {
        struct timespec ts;
        clock_gettime(CLOCK_MONOTONIC, &ts);
        return ts.tv_sec + 1e-9 * ts.tv_nsec;
    }

    AllTables<T>& alltables;
    const int n;
    const int nthreads;
    const int ires_len;
    double es;

    std::vector<int> cnt, pre, nl, en, loc;
    std::vector<double> cai;
    std::vector<unsigned char> leg;

    Table tN, tC, tM1, tM2, tMulti;
    std::vector<Cell> bufF;           // F(0, j): cnt[0] x cnt[j] block per j
    std::vector<Cell*> rowF;

#ifdef __linux__
    pthread_barrier_t barrier;
#else
    std::mutex barrier_mutex;
    std::condition_variable barrier_cv;
    int barrier_remaining = nthreads;
    int barrier_generation = 0;
#endif
    std::unique_ptr<std::atomic<int>[]> next; // next[k]: next unclaimed cell of anti-diagonal k

    void wait_at_barrier() {
#ifdef __linux__
        pthread_barrier_wait(&barrier);
#else
        std::unique_lock<std::mutex> lock(barrier_mutex);
        const int generation = barrier_generation;
        if (--barrier_remaining == 0) {
            barrier_remaining = nthreads;
            ++barrier_generation;
            lock.unlock();
            barrier_cv.notify_all();
        } else {
            // A worker may reach the next diagonal before this one wakes up.
            barrier_cv.wait(lock, [&] { return barrier_generation != generation; });
        }
#endif
    }

    void alloc(Table& t) {
        size_t total = 0;
        for (int j = 0; j < n; ++j) total += (size_t)cnt[j] * pre[j + 1];
        t.buf.resize(total);          // Cell() == "no state"
        t.row.resize(n);
        size_t off = 0;
        for (int j = 0; j < n; ++j) { t.row[j] = t.buf.data() + off; off += (size_t)cnt[j] * pre[j + 1]; }
    }

    inline Cell* cell(Table& t, int i, int j) const { return t.row[j] + (size_t)cnt[j] * pre[i]; }
    inline int NL(int p, int a) const { return nl[p * PT_MAXC + a]; }     // nucleotide code
    inline int EN(int p, int a) const { return en[p * PT_MAXC + a]; }     // energy base (1..4)
    inline double CAI(int p, int a) const { return cai[p * PT_MAXC + a]; }
    // may local nucleotide a at p be followed by local nucleotide b at p+1 ?
    inline bool L(int p, int a, int b) const { return leg[(p * PT_MAXC + a) * PT_MAXC + b]; }
    static inline bool has(const Cell& s) { return s.m != NONE; }

    // same rule as update() of the serial code: keep the first best
    static inline void relax(Cell& t, T score, int i1, int i2, int i3, Manner m, int lpp, int cross) {
        if (!has(t) || score > t.score) {
            t.score = score; t.i1 = i1; t.i2 = i2; t.i3 = i3; t.m = m; t.lpp = lpp; t.cross = cross;
        }
    }
    static inline State<T> to_state(const Cell& c) {
        return State<T>(c.score, c.i1, c.i2, c.i3, -1, c.m, -1, c.lpp, c.cross);
    }
    // S shares the N table here; restore the S manners expected by the backtracking
    static inline State<T> to_S_state(const Cell& c) {
        State<T> s = to_state(c);
        s.MANNER = (c.m == MANNER_N_EtoN) ? MANNER_S_EtoS : MANNER_NONEtoS;
        return s;
    }

    static void* thread_entry(void* p) {
        ThreadArg* arg = (ThreadArg*)p;
        arg->dp->worker(arg->tid);
        return NULL;
    }

#ifdef __linux__
    // -pin 1: one thread per physical core first, -pin 2: fill both SMT siblings of a core first.
    // Assumes the usual Linux numbering: cpu c and cpu c + ncpu/2 share a physical core.
    void pin_thread(int tid) {
        const int ncpu = sysconf(_SC_NPROCESSORS_ONLN), half = std::max(1, ncpu / 2);
        int cpu = (pt_pin == 1) ? tid % ncpu : ((tid / 2) % half + (tid % 2) * half);
        cpu_set_t set;
        CPU_ZERO(&set); CPU_SET(cpu, &set);
        pthread_setaffinity_np(pthread_self(), sizeof(set), &set);
    }
#endif

    void worker(int tid) {
#ifdef __linux__
        if (pt_pin) pin_thread(tid);
#endif
        ThreadStat& st = stats[tid];
        double t_prev = pt_stat ? now() : 0;
        int last_progress = -1;
        for (int k = 1; k < n; ++k) {
            const int cells = n - k;
            double stage_wait = 0;
            if (nthreads > cells) {
                // Nested Parallelism
                // Assign one worker per cell before assigning second and third lanes.
                // All workers (including spare ones) participate in both stage barriers.
                const int i = tid % cells, lane = tid / cells;
                const int lanes = std::min(3, 1 + (nthreads - 1 - i) / cells);
                auto sync_stage = [&] {
                    const double start = pt_stat ? now() : 0;
                    wait_at_barrier();
                    if (pt_stat) stage_wait += now() - start;
                };

                if (lane == 0) compute_cell<Part::C>(i, i + k);
                if (lanes == 1) compute_cell<Part::N>(i, i + k);
                else if (lane == 1 || lane == 2)
                    compute_cell<Part::N>(i, i + k, lane - 1, lanes - 1);
                sync_stage();

                if (lane == 0 || lane == 2)
                    compute_cell<Part::M2>(i, i + k, lane / 2, lanes == 3 ? 2 : 1);
                if (lane == (lanes > 1 ? 1 : 0) && i == 0)
                    compute_cell<Part::F>(i, i + k);
                sync_stage();

                if (lane == 0) compute_cell<Part::M1>(i, i + k);
                if (lane == (lanes > 1 ? 1 : 0)) compute_cell<Part::Multi>(i, i + k);
            } else if (pt_sched == 1) {
                // static scheduling: thread tid owns a fixed contiguous share of the anti-diagonal
                const int s = (long long)cells * tid / nthreads, e = (long long)cells * (tid + 1) / nthreads;
                for (int i = s; i < e; ++i) compute_cell(i, i + k);
            } else {
                // dynamic scheduling: grab the next chunk of cells of this anti-diagonal
                const int auto_chunk = 1LL * CHUNK * nthreads > cells ? CHUNK : 1;
                const int chunk = pt_chunk > 0 ? pt_chunk : auto_chunk;
                while (true) {
                    int s = next[k].fetch_add(chunk);
                    if (s >= cells) break;
                    int e = std::min(cells, s + chunk);
                    for (int i = s; i < e; ++i) compute_cell(i, i + k);
                }
            }
            double t_done = 0;
            if (pt_stat) {
                t_done = now();
                st.diag_compute[k] = t_done - t_prev - stage_wait;
                st.compute += st.diag_compute[k];
                st.wait += stage_wait;
            }
            if (nthreads > 1) wait_at_barrier(); // anti-diagonal k is complete
            if (pt_stat) {
                double t = now();
                st.wait += t - t_done;
                if (tid == 0) diag_wall[k] = t - t_prev;
                t_prev = t;
            }
            if (tid == 0 && !pt_stat) {
                const int progress = 100LL * k / (n - 1);
                if (progress != last_progress) {
                    last_progress = progress;
                    const int filled = progress / 2;
                    std::cout << std::fixed << std::left << "\rProcessing: ["
                              << std::string(filled, '=') << std::string(50 - filled, ' ')
                              << "]  " << progress << '%';
                    if (progress == 100) std::cout << '\n';
                    std::cout << std::flush;
                }
            }
        }
    }

    enum class Part { All, N, C, M2, F, M1, Multi };

    // Partition output states, never the candidate order within a state.
    template<Part part = Part::All>
    void compute_cell(const int i, const int j, int offset = 0, int stride = 1) {
        constexpr bool all = part == Part::All;
        constexpr bool do_m1 = all || part == Part::M1;
        constexpr bool do_multi = all || part == Part::Multi;
        const int ci = cnt[i], cj = cnt[j];
        const int i1 = i + 1, j1 = j - 1;
        const int ci1 = cnt[i1], cj1 = cnt[j1];
        const int xd = isCrossTalk(i, j, ires_len);   // is (i, j) an IRES/CDS cross pair
        const double xpen = xd * crosspair_penalty;

        // ---------- N (unpaired run i..j; also serves as S when the length is <= SINGLE_MAX_LEN)
        if constexpr (all || part == Part::N) {
            Cell* Nc = cell(tN, i, j);
            const Cell* Np = cell(tN, i, j1);
            for (int a = offset; a < ci; a += stride)
                for (int b = 0; b < cj; ++b)
                    for (int b1 = 0; b1 < cj1; ++b1) {
                        const Cell& s = Np[a * cj1 + b1];
                        if (!has(s) || !L(j1, b1, b)) continue;
                        relax(Nc[a * cj + b], s.score + CAI(j, b), GetIndex(i, NL(i, a), NL(j1, b1)), -1, -1, MANNER_N_EtoN, -1, s.cross);
                    }
        }

        if (j - i > HAIRPIN_GAP) {
            Cell* Cc = cell(tC, i, j);
            Cell* M1c = cell(tM1, i, j);
            Cell* M2c = cell(tM2, i, j);
            Cell* Mc = cell(tMulti, i, j);

            // ---------- C (i pairs with j)
            // exp03: every target state Cc[a * cj + b] sees its candidates in the same order as before
            // (hairpin; interior loops in (l1, l2, bq1, bj1, ap, bq, ai1, bp1) order; stacking; left bulge
            // in (l, ap, bj1, ai1, bp1) order; multiloop), so relax() keeps the same first best. But the
            // enumeration of the inner pair and all its checks now run once per cell instead of once per
            // (a, b): for the interior loops and the left bulge the (b, a) loops are innermost.
            if constexpr (all || part == Part::C) {
                const Cell* Nin = cell(tN, i1, j1);
                const Cell* Cin = cell(tC, i1, j1);
                const Cell* Min = cell(tMulti, i1, j1);
                int e_i[PT_MAXC], e_j[PT_MAXC];
                double cai_i[PT_MAXC], cai_j[PT_MAXC];
                bool ab[PT_MAXC][PT_MAXC];   // may (a at i) pair with (b at j)
                bool any_pair = false;
                for (int a = 0; a < ci; ++a) { e_i[a] = EN(i, a); cai_i[a] = CAI(i, a); }
                for (int b = 0; b < cj; ++b) { e_j[b] = EN(j, b); cai_j[b] = CAI(j, b); }
                for (int a = 0; a < ci; ++a)
                    for (int b = 0; b < cj; ++b) { ab[a][b] = _allowed_pairs[NL(i, a)][NL(j, b)]; any_pair |= ab[a][b]; }
                // bl[x]: targets b reachable from local nucleotide x at j-1 (L(j1, x, b)), nbl[x] of them
                int bl[PT_MAXC][PT_MAXC], nbl[PT_MAXC];
                for (int x = 0; x < cj1; ++x) {
                    nbl[x] = 0;
                    for (int b = 0; b < cj; ++b) if (L(j1, x, b)) bl[x][nbl[x]++] = b;
                }

                if (any_pair) {
                    // N -> C (hairpin), per (b, a) as before
                    for (int b = 0; b < cj; ++b) {
                        const int ej = e_j[b];
                        const double caij = cai_j[b];
                        for (int a = 0; a < ci; ++a) {
                            if (!ab[a][b]) continue;
                            const int ei = e_i[a];
                            const double caii = cai_i[a];
                            Cell& t = Cc[a * cj + b]; // may already hold a special hairpin
                            for (int a1 = 0; a1 < ci1; ++a1) {
                                if (!L(i, a, a1)) continue;
                                for (int b1 = 0; b1 < cj1; ++b1) {
                                    const Cell& s = Nin[a1 * cj1 + b1];
                                    if (!has(s) || !L(j1, b1, b)) continue;
                                    T sc = -(es * v_score_hairpin(i, j, ei, EN(i1, a1), EN(j1, b1), ej)) + s.score;
                                    sc += caij; sc += caii; sc -= xpen;
                                    relax(t, sc, GetIndex(i1, NL(i1, a1), NL(j1, b1)), -1, -1, MANNER_NtoC, -1, s.cross + xd);
                                }
                            }
                        }
                    }

                    // C + S -> C (right bulge) and S + C + S -> C (interior loop); inner pair (p, q)
                    for (int l1 = std::min(SINGLE_MAX_LEN, j - 4); l1 >= 1; --l1) {
                        const int q = j1 - l1, q1 = q + 1;
                        if (q - i1 <= HAIRPIN_GAP) continue;
                        const int cq = cnt[q], cq1 = cnt[q1];
                        const Cell* Sr = cell(tN, q1, j1);
                        for (int l2 = 0; l2 <= SINGLE_MAX_LEN - l1; ++l2) {
                            const int p = i1 + l2;
                            if (q - p <= HAIRPIN_GAP) break;
                            const int cp = cnt[p], p1 = p - 1, cp1 = cnt[p1];
                            const Cell* Cpq = cell(tC, p, q);
                            const Cell* Sl = l2 ? cell(tN, i1, p1) : NULL;
                            for (int bq1 = 0; bq1 < cq1; ++bq1)
                                for (int bj1 = 0; bj1 < cj1; ++bj1) {
                                    const Cell& sr = Sr[bq1 * cj1 + bj1];
                                    const int nb = nbl[bj1];
                                    if (!has(sr) || nb == 0) continue;
                                    const int* bs = bl[bj1];
                                    const int idx_sr = GetIndex(q1, NL(q1, bq1), NL(j1, bj1));
                                    const int ej1 = EN(j1, bj1), eq1 = EN(q1, bq1);
                                    for (int ap = 0; ap < cp; ++ap)
                                        for (int bq = 0; bq < cq; ++bq) {
                                            const Cell& c = Cpq[ap * cq + bq];
                                            if (!has(c) || !L(q, bq, bq1)) continue;
                                            const int idx_c = GetIndex(p, NL(p, ap), NL(q, bq));
                                            const int ep = EN(p, ap), eq = EN(q, bq);
                                            if (l2 == 0) {
                                                for (int k = 0; k < nb; ++k) {
                                                    const int b = bs[k], ej = e_j[b];
                                                    const double caij = cai_j[b];
                                                    for (int a = 0; a < ci; ++a) {
                                                        if (!ab[a][b] || !L(i, a, ap)) continue;
                                                        const int ei = e_i[a];
                                                        T sc = -(es * v_score_single(i, j, p, q, ei, ep, ej1, ej,
                                                                                     ei, ep, eq, eq1))
                                                               + sr.score + c.score;
                                                        sc += caij; sc += cai_i[a]; sc -= xpen;
                                                        relax(Cc[a * cj + b], sc, idx_c, idx_sr, -1, MANNER_C_StoC, -1, sr.cross + c.cross + xd);
                                                    }
                                                }
                                            } else {
                                                for (int ai1 = 0; ai1 < ci1; ++ai1) {
                                                    const int ei1 = EN(i1, ai1);
                                                    for (int bp1 = 0; bp1 < cp1; ++bp1) {
                                                        const Cell& sl = Sl[ai1 * cp1 + bp1];
                                                        if (!has(sl) || !L(p1, bp1, ap)) continue;
                                                        const int idx_sl = GetIndex(i1, NL(i1, ai1), NL(p1, bp1));
                                                        const int ep1 = EN(p1, bp1);
                                                        for (int k = 0; k < nb; ++k) {
                                                            const int b = bs[k], ej = e_j[b];
                                                            const double caij = cai_j[b];
                                                            for (int a = 0; a < ci; ++a) {
                                                                if (!ab[a][b] || !L(i, a, ai1)) continue;
                                                                const int ei = e_i[a];
                                                                T sc = -(es * v_score_single(i, j, p, q, ei, ei1, ej1, ej,
                                                                                             ep1, ep, eq, eq1))
                                                                       + sr.score + c.score + sl.score;
                                                                sc += caij; sc += cai_i[a]; sc -= xpen;
                                                                relax(Cc[a * cj + b], sc, idx_sl, idx_c, idx_sr, MANNER_S_C_StoC, -1, sr.cross + c.cross + sl.cross + xd);
                                                            }
                                                        }
                                                    }
                                                }
                                            }
                                        }
                                }
                        }
                    }

                    if (j - i > HAIRPIN_GAP + 2) {
                        // C -> C (stacking), per (b, a) as before
                        for (int b = 0; b < cj; ++b) {
                            const int ej = e_j[b];
                            const double caij = cai_j[b];
                            for (int a = 0; a < ci; ++a) {
                                if (!ab[a][b]) continue;
                                const int ei = e_i[a];
                                const double caii = cai_i[a];
                                Cell& t = Cc[a * cj + b];
                                for (int a1 = 0; a1 < ci1; ++a1) {
                                    if (!L(i, a, a1)) continue;
                                    for (int b1 = 0; b1 < cj1; ++b1) {
                                        const Cell& c = Cin[a1 * cj1 + b1];
                                        if (!has(c) || !L(j1, b1, b)) continue;
                                        T sc = -(es * v_score_single(i, j, i1, j1, ei, EN(i1, a1), EN(j1, b1), ej,
                                                                     ei, EN(i1, a1), EN(j1, b1), ej))
                                               + c.score;
                                        sc += caij; sc += caii; sc -= xpen;
                                        relax(t, sc, GetIndex(i1, NL(i1, a1), NL(j1, b1)), -1, -1, MANNER_CtoC, -1, c.cross + xd);
                                    }
                                }
                            }
                        }

                        // S + C -> C (left bulge); inner pair (p, j-1); (b, a) innermost
                        for (int l = 1; l <= SINGLE_MAX_LEN; ++l) {
                            const int p = i1 + l;
                            if (j1 - p <= HAIRPIN_GAP) break;
                            const int cp = cnt[p], p1 = p - 1, cp1 = cnt[p1];
                            const Cell* Cpj = cell(tC, p, j1);
                            const Cell* Sl = cell(tN, i1, p1);
                            for (int ap = 0; ap < cp; ++ap)
                                for (int bj1 = 0; bj1 < cj1; ++bj1) {
                                    const Cell& c = Cpj[ap * cj1 + bj1];
                                    const int nb = nbl[bj1];
                                    if (!has(c) || nb == 0) continue;
                                    const int* bs = bl[bj1];
                                    const int idx_c = GetIndex(p, NL(p, ap), NL(j1, bj1));
                                    const int ej1 = EN(j1, bj1), ep = EN(p, ap);
                                    for (int ai1 = 0; ai1 < ci1; ++ai1) {
                                        const int ei1 = EN(i1, ai1);
                                        for (int bp1 = 0; bp1 < cp1; ++bp1) {
                                            const Cell& sl = Sl[ai1 * cp1 + bp1];
                                            if (!has(sl) || !L(p1, bp1, ap)) continue;
                                            const int idx_sl = GetIndex(i1, NL(i1, ai1), NL(p1, bp1));
                                            const int ep1 = EN(p1, bp1);
                                            for (int k = 0; k < nb; ++k) {
                                                const int b = bs[k], ej = e_j[b];
                                                const double caij = cai_j[b];
                                                for (int a = 0; a < ci; ++a) {
                                                    if (!ab[a][b] || !L(i, a, ai1)) continue;
                                                    const int ei = e_i[a];
                                                    T sc = -(es * v_score_single(i, j, p, j1, ei, ei1, ej1, ej,
                                                                                 ep1, ep, ej1, ej))
                                                           + c.score + sl.score;
                                                    sc += caij; sc += cai_i[a]; sc -= xpen;
                                                    relax(Cc[a * cj + b], sc, idx_sl, idx_c, -1, MANNER_S_CtoC, -1, c.cross + sl.cross + xd);
                                                }
                                            }
                                        }
                                    }
                                }
                        }
                    }

                    // Multi -> C (close a multiloop), per (b, a) as before
                    for (int b = 0; b < cj; ++b) {
                        const int ej = e_j[b];
                        const double caij = cai_j[b];
                        for (int a = 0; a < ci; ++a) {
                            if (!ab[a][b]) continue;
                            const int ei = e_i[a];
                            const double caii = cai_i[a];
                            Cell& t = Cc[a * cj + b];
                            for (int a1 = 0; a1 < ci1; ++a1) {
                                if (!L(i, a, a1)) continue;
                                for (int b1 = 0; b1 < cj1; ++b1) {
                                    const Cell& s = Min[a1 * cj1 + b1];
                                    if (!has(s) || !L(j1, b1, b)) continue;
                                    T sc = -(es * v_score_multi(ei, ej)) + s.score;
                                    sc += caij; sc += caii; sc -= xpen;
                                    relax(t, sc, GetIndex(i1, NL(i1, a1), NL(j1, b1)), -1, -1, MANNER_MultitoC, -1, s.cross + xd);
                                }
                            }
                        }
                    }
                }
            }

            // ---------- M2(i, j) = M1(i, m-1) + C(m, j)
            if constexpr (all || part == Part::M2) {
                for (int m = i + HAIRPIN_GAP + 2; m <= j - HAIRPIN_GAP - 1; ++m) {
                    const int m1 = m - 1, cm = cnt[m], cm1 = cnt[m1];
                    const Cell* M1s = cell(tM1, i, m1);
                    const Cell* Cm = cell(tC, m, j);
                    for (int am = 0; am < cm; ++am)
                        for (int b = offset; b < cj; b += stride) {
                            const Cell& c = Cm[am * cj + b];
                            if (!has(c)) continue;
                            const T base = -(es * v_score_M1(EN(m, am), EN(j, b))) + c.score;
                            const int idx_c = GetIndex(m, NL(m, am), NL(j, b));
                            for (int bm1 = 0; bm1 < cm1; ++bm1) {
                                if (!L(m1, bm1, am)) continue;
                                for (int a = 0; a < ci; ++a) {
                                    const Cell& s = M1s[a * cm1 + bm1];
                                    if (!has(s)) continue;
                                    relax(M2c[a * cj + b], base + s.score, GetIndex(i, NL(i, a), NL(m1, bm1)), idx_c, s.i3 + 1, MANNER_M1_CtoM2, j, c.cross + s.cross);
                                }
                            }
                        }
                }
            }

            // ---------- M1 and Multi
            if constexpr (do_m1 || do_multi) {
                const Cell* M1p = cell(tM1, i, j1);
                const Cell* Mp = cell(tMulti, i, j1);
                for (int a = 0; a < ci; ++a)
                    for (int b = 0; b < cj; ++b) {
                        const int own = GetIndex(i, NL(i, a), NL(j, b));
                        const Cell& c = Cc[a * cj + b];
                        const Cell& m2 = M2c[a * cj + b];
                        Cell& tm1 = M1c[a * cj + b];
                        Cell& tmu = Mc[a * cj + b];

                        // C -> M1
                        if (do_m1 && has(c))
                            relax(tm1, -(es * v_score_M1(EN(i, a), EN(j, b))) + c.score, own, -1, 1, MANNER_CtoM1, j, c.cross);
                        for (int b1 = 0; b1 < cj1; ++b1) {
                            if (!L(j1, b1, b)) continue;
                            const int idx = GetIndex(i, NL(i, a), NL(j1, b1));
                            // M1 -> M1
                            const Cell& s = M1p[a * cj1 + b1];
                            if (do_m1 && has(s) && j - s.lpp <= SINGLE_MAX_LEN)
                                relax(tm1, s.score + CAI(j, b), idx, -1, s.i3, MANNER_M1_EtoM1, s.lpp, s.cross);
                            // Multi -> Multi
                            const Cell& u = Mp[a * cj1 + b1];
                            if (do_multi && has(u) && j - u.lpp <= SINGLE_MAX_LEN)
                                relax(tmu, u.score + CAI(j, b), idx, -1, u.i3, MANNER_Multi_EtoMulti, u.lpp, u.cross);
                        }
                        if (has(m2)) {
                            if (do_m1) relax(tm1, m2.score, own, -1, m2.i3, MANNER_M2toM1, m2.lpp, m2.cross);   // M2 -> M1
                            if (do_multi) relax(tmu, m2.score, own, -1, m2.i3, MANNER_M2toMulti, m2.lpp, m2.cross); // M2 -> Multi
                        }
                    }
            }

            // S(i, m-1) + M2(m, j) -> Multi(i, j)
            if (do_multi && i >= 1)
                for (int l = 1; l <= SINGLE_MAX_LEN; ++l) {
                    const int m = i + l, m1 = m - 1;
                    if (j - m <= HAIRPIN_GAP) break;
                    const int cm = cnt[m], cm1 = cnt[m1];
                    const Cell* M2m = cell(tM2, m, j);
                    const Cell* S = cell(tN, i, m1);
                    for (int am = 0; am < cm; ++am)
                        for (int b = 0; b < cj; ++b) {
                            const Cell& m2 = M2m[am * cj + b];
                            if (!has(m2)) continue;
                            const int idx_m2 = GetIndex(m, NL(m, am), NL(j, b));
                            for (int bm1 = 0; bm1 < cm1; ++bm1) {
                                if (!L(m1, bm1, am)) continue;
                                for (int a = 0; a < ci; ++a) {
                                    const Cell& s = S[a * cm1 + bm1];
                                    if (!has(s)) continue;
                                    relax(Mc[a * cj + b], m2.score + s.score, GetIndex(i, NL(i, a), NL(m1, bm1)), idx_m2, m2.i3, MANNER_S_M2toMulti, m2.lpp, m2.cross + s.cross);
                                }
                            }
                        }
                }
        }

        // ---------- F (exterior loop, prefix 0..j)
        if ((all || part == Part::F) && i == 0) {
            const int c0 = cnt[0];
            Cell* Fj = rowF[j];
            const Cell* Fp = rowF[j1];
            for (int a0 = 0; a0 < c0; ++a0)
                for (int b = 0; b < cj; ++b)
                    for (int b1 = 0; b1 < cj1; ++b1) {
                        const Cell& s = Fp[a0 * cj1 + b1];
                        if (!has(s) || !L(j1, b1, b)) continue;
                        relax(Fj[a0 * cj + b], s.score + CAI(j, b), GetIndex(0, NL(0, a0), NL(j1, b1)), -1, -1, MANNER_F_EtoF, -1, s.cross);
                    }
            for (int m = 0; m <= j - HAIRPIN_GAP - 1; ++m) {
                const int cm = cnt[m];
                const Cell* Cm = cell(tC, m, j);
                for (int am = 0; am < cm; ++am)
                    for (int b = 0; b < cj; ++b) {
                        const Cell& c = Cm[am * cj + b];
                        if (!has(c)) continue;
                        const double ext = es * v_score_external_paired(EN(m, am), EN(j, b));
                        const int idx_c = GetIndex(m, NL(m, am), NL(j, b));
                        if (m == 0) { // C -> F
                            relax(Fj[am * cj + b], c.score - ext, idx_c, -1, -1, MANNER_CtoF, -1, c.cross);
                        } else {      // F + C -> F
                            const int m1 = m - 1, cm1 = cnt[m1];
                            const Cell* Fm = rowF[m1];
                            for (int a0 = 0; a0 < c0; ++a0)
                                for (int bm1 = 0; bm1 < cm1; ++bm1) {
                                    const Cell& s = Fm[a0 * cm1 + bm1];
                                    if (!has(s) || !L(m1, bm1, am)) continue;
                                    relax(Fj[a0 * cj + b], s.score + c.score - ext, GetIndex(0, NL(0, a0), NL(m1, bm1)), idx_c, -1, MANNER_F_CtoF, -1, s.cross + c.cross);
                                }
                        }
                    }
            }
        }
    }
};

// Pthread version of LCDSfoldCAI_exact(). alltables.bestC must already hold
// the special hairpins. With full_export every state is copied back to
// alltables (needed by the circular composition); otherwise only the states
// on the optimal path are.
template<typename T>
void LCDSfold_exact_pthread(AllTables<T>& alltables, std::string& rna_seq, std::vector<int>& con_seq,
                            std::string& ami_seq, int ires_len, bool is_DN, int nthreads, bool full_export) {
    struct timespec ts;
    auto now = [&ts]() { clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; };
    const double t0 = now();
    PthreadExactDP<T> dp(alltables, rna_seq, con_seq, ami_seq, ires_len, is_DN, nthreads);
    const double t1 = now();
    dp.run();
    const double t2 = now();
    if (full_export) dp.export_all();
    else dp.export_path();
    const double t3 = now();
    if (pt_stat) dp.report(t1 - t0, t2 - t1, t3 - t2);
}
