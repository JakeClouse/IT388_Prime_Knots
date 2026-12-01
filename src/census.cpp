// census MAX_CROSSINGS [--plantri PATH] [--csv FILE]
// Generates and proves every prime knot with 3 to MAX_CROSSINGS crossings.

#include "prime_knots/generate.hpp"
#include "prime_knots/prove.hpp"

#include <link/link.h>
#include <snappea/snappeatriangulation.h>
#include <triangulation/dim3.h>

#include <mpi.h>
#include <omp.h>

#include <algorithm>
#include <climits>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <string>
#include <vector>

using namespace std;
using namespace prime_knots;
using regina::Link;
using regina::SnapPeaTriangulation;
using regina::Triangulation;

const int TRIES = 20;

// Prime knots with n crossings, up to mirror image (OEIS A002863).
const long known[] = {0, 0, 0, 1, 1, 2, 3, 7, 21, 49, 165, 552, 2176, 9988, 46972,
    253293, 1388705, 8053393};

int myRank, numRanks;

struct Knot {
    int n = 0;
    bool alt = false;
    string diagram;
    string sig;
    string key;
};

// What happened at each step, for the funnel table and the example pictures.
enum Stage {
    GRAPHS, FLYPE_REMOVED, ALTERNATING, DIAGRAMS, R3_REMOVED, PASS_REMOVED, SIMPLIFY_REMOVED,
    SNAPPY_FAILED, SNAPPY_MERGED, JONES_PROVED, COVER3_PROVED, COVER4_PROVED, COVER5_PROVED,
    COVER6_PROVED, COVER7_PROVED, RETRY_MERGED, MERGE_DISTINCT, UNRESOLVED, ALT_PROVEN, HYPERBOLIC_PROVEN,
    CERT_FAILED, NH_SIMPLIFY_REMOVED, UNKNOT_REMOVED, COMPOSITE_REMOVED, TORUS_PROVEN,
    SATELLITE_PROVEN, NH_MERGED, NH_OPEN, NUM_STAGES
};
const string STAGE_NAMES[NUM_STAGES] = {
    "plantri graphs", "flype_canonical removed", "alternating knots", "switch_crossings diagrams",
    "randomR3Prefilter removed", "reducingPassCheck removed", "simplifyToLocalMinimum removed",
    "snappyTri failed (non-hyperbolic)", "snappyTri duplicates merged", "Jones proved distinct",
    "cover index 3 proved distinct", "cover index 4 proved distinct",
    "cover index 5 proved distinct", "cover index 6 proved distinct", "cover index 7 proved distinct", "retry SnapPy merged",
    "distinct after merge", "unresolved", "alternating proven prime",
    "regina_certify hyperbolic proven", "hyperbolic certificate failed",
    "simplifyExhaustive removed", "unknot removed", "composite removed", "torus knot proven",
    "satellite proven", "non-hyperbolic duplicates merged", "non-hyperbolic unresolved"};
const int EXAMPLES = 3;

vector<vector<long>> counts;      // counts[stage][crossings]
vector<vector<Knot>> examples;    // examples[stage], diagram and the knot it matched
vector<Knot> provenKnots;         // every knot this rank proved, written out at the end

// Keeps the examples with the most crossings.
void addExample(int stage, const Knot& e) {
    vector<Knot>& list = examples[stage];
    if ((int)list.size() < EXAMPLES) {
        list.push_back(e);
        return;
    }
    int smallest = 0;
    for (int i = 1; i < (int)list.size(); i++)
        if (list[i].n < list[smallest].n) smallest = i;
    if (e.n > list[smallest].n) list[smallest] = e;
}

// Not thread safe: call it outside OpenMP loops or inside a critical section.
void record(int stage, int n, const string& diagram = "", const string& other = "") {
    counts[stage][n]++;
    if (!diagram.empty()) addExample(stage, {n, false, diagram, other, to_string(stage)});
}

// Which of two diagrams of the same knot to keep.
bool better(const Knot& a, const Knot& b) {
    if (a.n != b.n) return a.n < b.n;
    if (a.alt != b.alt) return a.alt;
    return a.diagram < b.diagram;
}

// ---------- MPI helpers ----------

double now() {
    MPI_Barrier(MPI_COMM_WORLD);
    return MPI_Wtime();
}

double startTime = 0;

// Rank 0 prints how far the run has got, so long jobs can be watched.
void progress(const string& message) {
    if (myRank == 0)
        cout << "[" << (long)(MPI_Wtime() - startTime) << "s] " << message << endl;
}

int owner(const string& key) {
    return hash<string>{}(key) % numRanks;
}

string pack(const Knot& k) {
    return to_string(k.n) + "\t" + (k.alt ? "1" : "0") + "\t" + k.diagram + "\t" + k.sig +
        "\t" + k.key;
}

Knot unpack(const string& line) {
    vector<string> parts;
    string part;
    stringstream in(line);
    while (getline(in, part, '\t')) parts.push_back(part);
    while (parts.size() < 5) parts.push_back("");
    Knot k;
    k.n = stoi(parts[0]);
    k.alt = parts[1] == "1";
    k.diagram = parts[2];
    k.sig = parts[3];
    k.key = parts[4];
    return k;
}

// Sends knots[i] to rank dest[i] and returns the knots this rank receives.
vector<Knot> sendTo(const vector<Knot>& knots, const vector<int>& dest) {
    vector<string> out(numRanks);
    for (size_t i = 0; i < knots.size(); i++)
        out[dest[i]] += pack(knots[i]) + "\n";

    string sendBuf;
    vector<int> sendCounts(numRanks), sendDispl(numRanks);
    for (int p = 0; p < numRanks; p++) {
        sendDispl[p] = sendBuf.size();
        sendCounts[p] = out[p].size();
        sendBuf += out[p];
    }
    if (sendBuf.size() > INT_MAX) {
        cerr << "too much data for one rank, use more ranks\n";
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    vector<int> recvCounts(numRanks), recvDispl(numRanks);
    MPI_Alltoall(sendCounts.data(), 1, MPI_INT, recvCounts.data(), 1, MPI_INT, MPI_COMM_WORLD);
    long total = 0;
    for (int p = 0; p < numRanks; p++) {
        recvDispl[p] = total;
        total += recvCounts[p];
    }
    if (total > INT_MAX) {
        cerr << "too much data for one rank, use more ranks\n";
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    string recvBuf(total, ' ');
    MPI_Alltoallv(sendBuf.data(), sendCounts.data(), sendDispl.data(), MPI_CHAR,
        recvBuf.data(), recvCounts.data(), recvDispl.data(), MPI_CHAR, MPI_COMM_WORLD);

    vector<Knot> result;
    stringstream in(recvBuf);
    string line;
    while (getline(in, line))
        if (!line.empty()) result.push_back(unpack(line));
    return result;
}

// Every rank runs plantri and keeps every numRanks-th graph.
string myGraphs(int n, const string& plantri) {
    string command = plantri_command(n, 0, 1, plantri) + " 2>/dev/null";
    FILE* pipe = popen(command.c_str(), "r");
    if (!pipe) throw runtime_error("cannot run " + command);
    string keep, line;
    char buf[4096];
    long count = 0;
    while (fgets(buf, sizeof buf, pipe)) {
        line += buf;
        if (line.back() != '\n') continue;
        if (count % numRanks == myRank) keep += line;
        count++;
        line = "";
    }
    if (pclose(pipe) != 0 || count == 0) {
        cerr << "plantri failed: " << command << '\n';
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    return keep;
}

// ---------- Regina helpers ----------

bool hasAngles(const Triangulation<3>& tri) {
    for (auto* v : tri.vertices())
        if (!v->isIdeal()) return false;
    return tri.hasStrictAngleStructure();
}

// Tries a few triangulations of the complement before the slow search.
bool certifyHyperbolic(const Knot& k) {
    Link knot = Link::fromSig(k.diagram);
    Triangulation<3> first = knot.complement();
    if (hasAngles(first)) return true;
    try {
        if (hasAngles(Triangulation<3>::fromIsoSig(k.sig))) return true;
    } catch (const exception&) {
    }
    SnapPeaTriangulation tri(knot);
    for (int i = 0; i < TRIES; i++) {
        tri.randomise();
        Triangulation<3> t(tri);
        t.simplify();
        if (hasAngles(t)) return true;
    }
    return regina_certify(first, "hyperbolic");
}

// Canonical signatures from random retriangulations of the same knot.
vector<string> moreSigs(const Knot& k) {
    vector<string> sigs = {k.sig};
    try {
        SnapPeaTriangulation tri(Link::fromSig(k.diagram));
        for (int i = 0; i < TRIES; i++) {
            try {
                tri.randomise();
                auto s = tri.solutionType();
                if (s == SnapPeaTriangulation::Solution::Geometric ||
                    s == SnapPeaTriangulation::Solution::Nongeometric)
                    sigs.push_back(tri.canonise().isoSig());
            } catch (const exception&) {
            }
        }
    } catch (const exception&) {
    }
    return sigs;
}

// Searching nearby triangulations can take forever, so stop after this many.
const int SEARCH_LIMIT = 2000;

// Smallest signature among nearby triangulations. Equal results mean the same knot.
string minSig(Triangulation<3> tri) {
    tri.simplify();
    string best = tri.isoSig();
    int count = 0;
    tri.retriangulate(1, 1, nullptr, [&](const Triangulation<3>& t) {
        string s = t.isoSig();
        if (s < best) best = s;
        count++;
        return count >= SEARCH_LIMIT;
    });
    return best;
}

// True if some diagram within `height` extra crossings has fewer crossings.
// Stops after a fixed number of diagrams so it can't run forever.
bool shrinks(const Link& knot, int height) {
    size_t n = knot.size();
    bool found = false;
    long count = 0;
    knot.rewrite(height, 1, nullptr, [&](const string&, const Link& d) {
        if (d.size() < n) found = true;
        count++;
        return found || count >= 50 * SEARCH_LIMIT;
    });
    return found;
}

// True if the two complements have a common triangulation nearby.
bool sameComplement(Triangulation<3> a, Triangulation<3> b) {
    a.simplify();
    b.simplify();
    if (a.isoSig() == b.isoSig()) return true;
    set<string> seen;
    a.retriangulate(1, 1, nullptr, [&](const Triangulation<3>& t) {
        seen.insert(t.isoSig());
        return (int)seen.size() >= SEARCH_LIMIT;
    });
    bool found = false;
    int count = 0;
    b.retriangulate(1, 1, nullptr, [&](const Triangulation<3>& t) {
        if (seen.count(t.isoSig())) found = true;
        count++;
        return found || count >= SEARCH_LIMIT;
    });
    return found;
}

// An alternating knot cannot have a non-alternating diagram with the same or fewer crossings.
bool provenApart(const Knot& a, const Knot& b) {
    if (a.alt && b.alt) return true;
    if (a.alt && b.n <= a.n) return true;
    if (b.alt && a.n <= b.n) return true;
    return false;
}

bool shareSig(const vector<string>& a, const vector<string>& b) {
    for (const string& x : a)
        for (const string& y : b)
            if (x == y) return true;
    return false;
}

// ---------- Stages ----------

// Counts one event inside an OpenMP loop. The caller adds c and ex to the totals.
void note(vector<long>& c, vector<Knot>& ex, int stage, int n, const Link& d) {
    c[stage]++;
    if (c[stage] <= EXAMPLES) ex.push_back({n, false, d.sig(), "", to_string(stage)});
}

// 1. plantri graphs -> alternating knots and non-alternating diagrams.
vector<Knot> generateCandidates(int maxN, const string& plantri) {
    vector<Knot> all;
    for (int n = 3; n <= maxN; n++) {
        vector<AlternatingCandidate> graphs;
        stringstream in(myGraphs(n, plantri));
        gen_alternating(in, n, [&](AlternatingCandidate&& c) { graphs.push_back(move(c)); });

        counts[GRAPHS][n] += graphs.size();
        progress("generating " + to_string(n) + " crossings");

#pragma omp parallel for schedule(dynamic, 1)
        for (int i = 0; i < (int)graphs.size(); i++) {
            vector<Knot> found;
            vector<long> c(NUM_STAGES, 0);
            vector<Knot> ex;
            try {
                const Link& alt = graphs[i].alternating;
                if (!flype_canonical(graphs[i].graph)) {
                    note(c, ex, FLYPE_REMOVED, n, alt);
                } else {
                    note(c, ex, ALTERNATING, n, alt);
                    found.push_back({n, true, alt.sig(), snappyTri(alt, TRIES), ""});
                    switch_crossings(graphs[i].graph, [&](Link&& d) {
                        note(c, ex, DIAGRAMS, n, d);
                        if (!randomR3Prefilter(d)) {
                            note(c, ex, R3_REMOVED, n, d);
                            return;
                        }
                        if (!reducingPassCheck(d)) {
                            note(c, ex, PASS_REMOVED, n, d);
                            return;
                        }
                        Link s(d);
                        s.simplifyToLocalMinimum();
                        if ((int)s.size() < n) {
                            note(c, ex, SIMPLIFY_REMOVED, n, d);
                            return;
                        }
                        found.push_back({n, false, d.sig(), snappyTri(d, TRIES), ""});
                    });
                }
                for (const Knot& k : found)
                    if (k.sig.empty()) note(c, ex, SNAPPY_FAILED, n, Link::fromSig(k.diagram));
            } catch (const exception& e) {
                cerr << "skipped a graph: " << e.what() << '\n';
            }
#pragma omp critical
            {
                all.insert(all.end(), found.begin(), found.end());
                for (int s = 0; s < NUM_STAGES; s++) counts[s][n] += c[s];
                for (const Knot& e : ex) addExample(stoi(e.key), e);
            }
        }
    }
    return all;
}

// 2. Diagrams with the same complement signature are the same knot.
vector<Knot> removeDuplicates(const vector<Knot>& knots) {
    vector<int> dest;
    for (const Knot& k : knots) dest.push_back(owner(k.sig));
    vector<Knot> mine = sendTo(knots, dest);

    map<string, int> best;
    for (int i = 0; i < (int)mine.size(); i++) {
        if (!best.count(mine[i].sig)) {
            best[mine[i].sig] = i;
            continue;
        }
        int b = best[mine[i].sig];
        if (better(mine[i], mine[b])) {
            record(SNAPPY_MERGED, mine[b].n, mine[b].diagram, mine[i].diagram);
            best[mine[i].sig] = i;
        } else {
            record(SNAPPY_MERGED, mine[i].n, mine[i].diagram, mine[b].diagram);
        }
    }
    vector<Knot> result;
    for (auto& [sig, i] : best) result.push_back(mine[i]);
    return result;
}

// Merges knots that share a signature and keeps the ones proven different from the rest.
void mergeGroup(const vector<Knot>& knots, const vector<int>& group, vector<int>& finished,
    vector<int>& unresolved) {
    int g = group.size();
    vector<vector<string>> sigs(g);
#pragma omp parallel for schedule(dynamic, 1)
    for (int i = 0; i < g; i++) sigs[i] = moreSigs(knots[group[i]]);

    vector<int> label(g);
    for (int i = 0; i < g; i++) label[i] = i;
    for (int i = 0; i < g; i++) {
        for (int j = 0; j < i; j++) {
            if (label[i] != label[j] && shareSig(sigs[i], sigs[j])) {
                int old = label[i];
                for (int& l : label)
                    if (l == old) l = label[j];
            }
        }
    }

    map<int, int> best;
    for (int i = 0; i < g; i++) {
        if (!best.count(label[i]) || better(knots[group[i]], knots[group[best[label[i]]]]))
            best[label[i]] = i;
    }
    for (int i = 0; i < g; i++) {
        const Knot& kept = knots[group[best[label[i]]]];
        if (best[label[i]] != i)
            record(RETRY_MERGED, knots[group[i]].n, knots[group[i]].diagram, kept.diagram);
    }
    for (auto& [l, a] : best) {
        bool apart = true;
        for (auto& [l2, b] : best)
            if (a != b && !provenApart(knots[group[a]], knots[group[b]])) apart = false;
        if (apart) {
            finished.push_back(group[a]);
            record(MERGE_DISTINCT, knots[group[a]].n, knots[group[a]].diagram);
        } else {
            unresolved.push_back(group[a]);
            record(UNRESOLVED, knots[group[a]].n, knots[group[a]].diagram);
        }
    }
}

// 3. Split by Jones polynomial, then by cover homology, then merge leftovers.
void splitByInvariants(vector<Knot>& hyp, vector<int>& finished, vector<int>& unresolved) {
#pragma omp parallel for schedule(dynamic, 16)
    for (int i = 0; i < (int)hyp.size(); i++) {
        try {
            hyp[i].key = polynomial(Link::fromSig(hyp[i].diagram), false);
        } catch (const exception&) {
            hyp[i].key = "unknown";
        }
    }

    vector<int> dest;
    for (const Knot& k : hyp) dest.push_back(owner(k.key));
    hyp = sendTo(hyp, dest);

    vector<int> everyone(hyp.size());
    iota(everyone.begin(), everyone.end(), 0);
    size_t before = finished.size();
    vector<vector<int>> groups = refine({everyone}, [&](int i) { return hyp[i].key; }, finished);
    for (size_t i = before; i < finished.size(); i++)
        record(JONES_PROVED, hyp[finished[i]].n, hyp[finished[i]].diagram);

    for (int index = 3; index <= 7; index++) {
        vector<int> todo;
        for (auto& g : groups) todo.insert(todo.end(), g.begin(), g.end());
        vector<string> cover(hyp.size());
        int maxGenerators = index == 7 ? 3 : 6;   // index 7 is only fast with 3 generators
#pragma omp parallel for schedule(dynamic, 1)
        for (int i = 0; i < (int)todo.size(); i++) {
            try {
                cover[todo[i]] = cover_homology(Link::fromSig(hyp[todo[i]].diagram), index, maxGenerators);
            } catch (const exception&) {
                cover[todo[i]] = "";
            }
        }
        before = finished.size();
        groups = refine(groups, [&](int i) { return cover[i]; }, finished);
        for (size_t i = before; i < finished.size(); i++)
            record(COVER3_PROVED + index - 3, hyp[finished[i]].n, hyp[finished[i]].diagram);
    }

    for (auto& g : groups) mergeGroup(hyp, g, finished, unresolved);
}

// 4. A strict angle structure proves a knot is hyperbolic, so prime.
//    Alternating knots are already proven by the flyping theorem.
void proveHyperbolic(const vector<Knot>& hyp, const vector<int>& finished,
    const vector<int>& unresolved, vector<long>& proven, vector<long>& open) {
    vector<int> ok(finished.size(), 0);
#pragma omp parallel for schedule(dynamic, 1)
    for (int i = 0; i < (int)finished.size(); i++) {
        const Knot& k = hyp[finished[i]];
        try {
            ok[i] = k.alt || certifyHyperbolic(k);
        } catch (const exception&) {
        }
    }
    for (int i = 0; i < (int)finished.size(); i++) {
        const Knot& k = hyp[finished[i]];
        if (ok[i]) {
            proven[k.n]++;
            record(k.alt ? ALT_PROVEN : HYPERBOLIC_PROVEN, k.n, k.diagram);
            provenKnots.push_back({k.n, k.alt, k.diagram, k.sig, "hyperbolic"});
        } else {
            open[k.n]++;
            record(CERT_FAILED, k.n, k.diagram);
        }
    }
    for (int i : unresolved) open[hyp[i].n]++;
}

// 5. Non-hyperbolic knots: torus knots and satellites. Unknots and composites are dropped.
void handleNonHyperbolic(vector<Knot>& nonhyp, int maxN, vector<long>& proven,
    vector<long>& open) {
    vector<int> torusP, torusQ;
    vector<string> torusHomfly;
    for (int p = 2; p <= maxN; p++) {
        for (int q = p + 1; (p - 1) * q <= maxN; q++) {
            if (gcd(p, q) != 1) continue;
            Link t;
            t.insertTorusLink(p, q);
            torusP.push_back(p);
            torusQ.push_back(q);
            torusHomfly.push_back(polynomial(t, true));
        }
    }

    // Spread these knots evenly over the ranks, since some take much longer than others.
    vector<int> spread;
    for (const Knot& k : nonhyp) spread.push_back(owner(k.diagram));
    nonhyp = sendTo(nonhyp, spread);

#pragma omp parallel for schedule(dynamic, 1)
    for (int i = 0; i < (int)nonhyp.size(); i++) {
        Knot& k = nonhyp[i];
        k.key = "open";
        // Cheap checks first, the satellite and prime checks are slow.
        try {
            Link knot = Link::fromSig(k.diagram);

            // Drawings of smaller knots (some only shrink after adding 2 crossings).
            if (!k.alt && shrinks(knot, 2)) {
                k.key = "drop simplify";
                continue;
            }

            Triangulation<3> c = knot.complement();
            if (c.isSolidTorus()) {
                k.key = "drop unknot";
                continue;
            }

            // A torus knot with fewer crossings than this diagram is a smaller knot.
            string homfly = polynomial(knot, true);
            for (int j = 0; j < (int)torusP.size(); j++) {
                if (homfly != torusHomfly[j]) continue;
                Link t;
                t.insertTorusLink(torusP[j], torusQ[j]);
                if (sameComplement(c, t.complement())) {
                    if ((torusP[j] - 1) * torusQ[j] < k.n) k.key = "drop simplify";
                    else k.key = "torus " + to_string(torusP[j]) + "," + to_string(torusQ[j]);
                    break;
                }
            }
            if (k.key != "open") continue;

            // Composite knots are satellites too, so the prime check tells them apart.
            if (regina_certify(c, "satellite")) {
                if (regina_certify(c, "prime")) {
                    k.key = "satellite " + homfly;
                    k.sig = minSig(c);
                } else {
                    k.key = "drop composite";
                }
            }
        } catch (const exception&) {
        }
    }

    vector<Knot> keep;
    for (const Knot& k : nonhyp) {
        if (k.key == "drop simplify") record(NH_SIMPLIFY_REMOVED, k.n, k.diagram);
        else if (k.key == "drop unknot") record(UNKNOT_REMOVED, k.n, k.diagram);
        else if (k.key == "drop composite") record(COMPOSITE_REMOVED, k.n, k.diagram);
        else keep.push_back(k);
    }
    vector<int> dest(keep.size(), 0);
    vector<Knot> all = sendTo(keep, dest);
    if (myRank != 0) return;

    map<string, vector<int>> byKey;
    for (int i = 0; i < (int)all.size(); i++) {
        if (all[i].key == "open") {
            open[all[i].n]++;
            record(NH_OPEN, all[i].n, all[i].diagram);
        } else {
            byKey[all[i].key].push_back(i);
        }
    }
    for (auto& [key, members] : byKey) {
        // Same p,q means the same torus knot. Satellites match by signature.
        bool torus = key.rfind("torus", 0) == 0;
        map<string, int> best;
        for (int i : members) {
            string id = torus ? key : all[i].sig;
            if (!best.count(id) || better(all[i], all[best[id]])) best[id] = i;
        }
        for (int i : members) {
            int b = best[torus ? key : all[i].sig];
            if (b != i) record(NH_MERGED, all[i].n, all[i].diagram, all[b].diagram);
        }
        vector<int> reps;
        for (auto& [id, i] : best) reps.push_back(i);

        // Different signatures can still be the same knot, so compare them directly.
        for (int a = 0; a < (int)reps.size(); a++) {
            for (int b = a + 1; b < (int)reps.size(); b++) {
                if (torus || reps[a] < 0 || reps[b] < 0) continue;
                if (!sameComplement(Link::fromSig(all[reps[a]].diagram).complement(),
                        Link::fromSig(all[reps[b]].diagram).complement()))
                    continue;
                int keep = better(all[reps[a]], all[reps[b]]) ? reps[a] : reps[b];
                int drop = keep == reps[a] ? reps[b] : reps[a];
                record(NH_MERGED, all[drop].n, all[drop].diagram, all[keep].diagram);
                reps[a] = keep;
                reps[b] = -1;
            }
        }

        int left = 0;
        for (int r : reps)
            if (r >= 0) left++;
        for (int r : reps) {
            if (r < 0) continue;
            if (left == 1) {
                proven[all[r].n]++;
                record(torus ? TORUS_PROVEN : SATELLITE_PROVEN, all[r].n, all[r].diagram);
                provenKnots.push_back({all[r].n, all[r].alt, all[r].diagram, all[r].sig,
                    torus ? "torus" : "satellite"});
            } else {
                open[all[r].n]++;
                record(NH_OPEN, all[r].n, all[r].diagram);
            }
        }
    }
}

// Prints the funnel table and writes funnel_N.csv and examples_N.txt next to the timing CSV.
void writeFunnel(int maxN, const string& csv, vector<Knot>& allExamples) {
    string dir = csv.rfind('/') == string::npos ? "" : csv.substr(0, csv.rfind('/') + 1);
    ofstream funnel(dir + "funnel_" + to_string(maxN) + ".csv");
    funnel << "step";
    for (int n = 3; n <= maxN; n++) funnel << "," << n;
    funnel << ",total\n";
    cout << "\nstep, at " << maxN << " crossings, all crossings\n";
    for (int s = 0; s < NUM_STAGES; s++) {
        long total = 0;
        funnel << STAGE_NAMES[s];
        for (int n = 3; n <= maxN; n++) {
            funnel << "," << counts[s][n];
            total += counts[s][n];
        }
        funnel << "," << total << "\n";
        if (total > 0) cout << STAGE_NAMES[s] << ", " << counts[s][maxN] << ", " << total << '\n';
    }

    // Keep the examples with the most crossings for each step.
    sort(allExamples.begin(), allExamples.end(), [](const Knot& a, const Knot& b) {
        if (stoi(a.key) != stoi(b.key)) return stoi(a.key) < stoi(b.key);
        return a.n > b.n;
    });
    vector<int> used(NUM_STAGES, 0);
    ofstream ex(dir + "examples_" + to_string(maxN) + ".txt");
    for (const Knot& e : allExamples) {
        int s = stoi(e.key);
        if (used[s] == EXAMPLES) continue;
        used[s]++;
        ex << STAGE_NAMES[s] << "\t" << e.n << "\t" << Link::fromSig(e.diagram).pd() << "\t";
        if (!e.sig.empty()) ex << Link::fromSig(e.sig).pd();
        ex << "\n";
    }
}

// ---------- Main ----------

int main(int argc, char** argv) {
    int provided;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
    MPI_Comm_rank(MPI_COMM_WORLD, &myRank);
    MPI_Comm_size(MPI_COMM_WORLD, &numRanks);

    if (argc < 2) {
        if (myRank == 0) cerr << "Usage: census MAX_CROSSINGS [--plantri PATH] [--csv FILE]\n";
        MPI_Finalize();
        return 1;
    }
    int maxN = stoi(argv[1]);
    string plantri = "plantri";
    string csv = "timing.csv";
    for (int i = 2; i + 1 < argc; i += 2) {
        if (string(argv[i]) == "--plantri") plantri = argv[i + 1];
        if (string(argv[i]) == "--csv") csv = argv[i + 1];
    }
    if (maxN < 3 || maxN > 17) {
        if (myRank == 0) cerr << "MAX_CROSSINGS must be between 3 and 17\n";
        MPI_Finalize();
        return 1;
    }

    vector<long> proven(maxN + 1, 0), open(maxN + 1, 0);
    counts.assign(NUM_STAGES, vector<long>(maxN + 1, 0));
    examples.assign(NUM_STAGES, {});
    double t0 = now();
    startTime = t0;
    progress("started with " + to_string(numRanks) + " ranks");

    vector<Knot> candidates = generateCandidates(maxN, plantri);
    double t1 = now();
    progress("1. generate done");

    vector<Knot> hyp, nonhyp;
    for (const Knot& k : candidates) {
        if (k.sig.empty()) nonhyp.push_back(k);
        else hyp.push_back(k);
    }
    candidates.clear();
    hyp = removeDuplicates(hyp);
    double t2 = now();
    progress("2. remove duplicates done");

    vector<int> finished, unresolved;
    splitByInvariants(hyp, finished, unresolved);
    double t3 = now();
    progress("3. split by invariants done");

    proveHyperbolic(hyp, finished, unresolved, proven, open);
    double t4 = now();
    progress("4. prove hyperbolic done");

    handleNonHyperbolic(nonhyp, maxN, proven, open);
    double t5 = now();
    progress("5. non-hyperbolic done");

    vector<long> provenAll(maxN + 1), openAll(maxN + 1);
    MPI_Reduce(proven.data(), provenAll.data(), maxN + 1, MPI_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
    MPI_Reduce(open.data(), openAll.data(), maxN + 1, MPI_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
    for (int s = 0; s < NUM_STAGES; s++) {
        vector<long> total(maxN + 1);
        MPI_Reduce(counts[s].data(), total.data(), maxN + 1, MPI_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
        counts[s] = total;
    }
    vector<Knot> myExamples;
    for (auto& e : examples) myExamples.insert(myExamples.end(), e.begin(), e.end());
    vector<int> toZero(myExamples.size(), 0);
    vector<Knot> allExamples = sendTo(myExamples, toZero);

    // Every rank writes the knots it proved, for comparing with the published tables.
    string dir = csv.rfind('/') == string::npos ? "" : csv.substr(0, csv.rfind('/') + 1);
    string knotDir = dir + "knots_" + to_string(maxN);
    if (myRank == 0) {
        filesystem::remove_all(knotDir);   // old files from a run with more ranks would be counted twice
        filesystem::create_directories(knotDir);
    }
    MPI_Barrier(MPI_COMM_WORLD);
    ofstream list(knotDir + "/rank" + to_string(myRank) + ".txt");
    for (const Knot& k : provenKnots)
        list << k.n << "\t" << (k.alt ? "a" : "n") << "\t" << k.key << "\t" << k.diagram << "\t"
             << k.sig << "\n";
    list.close();

    int status = 0;
    if (myRank == 0) {
        int threads = omp_get_max_threads();
        cout << "crossings proven unresolved expected match\n";
        for (int n = 3; n <= maxN; n++) {
            bool match = provenAll[n] == known[n] && openAll[n] == 0;
            if (!match) status = 1;
            cout << n << " " << provenAll[n] << " " << openAll[n] << " " << known[n] << " "
                 << (match ? "yes" : "NO") << '\n';
        }
        cout << (status == 0 ? "ALL MATCH" : "MISMATCH") << '\n';
        cout << "ranks=" << numRanks << " threads=" << threads << " seconds=" << t5 - t0 << '\n';

        bool newFile = !ifstream(csv).good();
        ofstream out(csv, ios::app);
        if (newFile)
            out << "max_crossings,ranks,threads,cores,total_s,generate_s,dedup_s,refine_s,"
                   "certify_s,nonhyperbolic_s,match\n";
        out << maxN << "," << numRanks << "," << threads << "," << numRanks * threads << ","
            << t5 - t0 << "," << t1 - t0 << "," << t2 - t1 << "," << t3 - t2 << ","
            << t4 - t3 << "," << t5 - t4 << "," << (status == 0 ? 1 : 0) << '\n';

        writeFunnel(maxN, csv, allExamples);
    }
    MPI_Finalize();
    return status;
}
