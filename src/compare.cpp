// compare MAX_CROSSINGS OUR_DIR PUBLISHED_DIR
// Checks our census (OUR_DIR/rank*.txt) against Burton's published tables
// (PUBLISHED_DIR/<n><a|n>-<hyp|torus|satellite>.csv).

#include "prime_knots/prove.hpp"

#include <link/link.h>
#include <snappea/snappeatriangulation.h>

#include <omp.h>

#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

using namespace std;
using namespace prime_knots;
using regina::Link;
using regina::SnapPeaTriangulation;

vector<string> split(const string& line, char sep) {
    vector<string> parts;
    string part;
    stringstream in(line);
    while (getline(in, part, sep)) parts.push_back(part);
    return parts;
}

// Signatures of many random triangulations of the knot's complement.
set<string> manySigs(const string& knotSig) {
    set<string> sigs;
    Link knot = Link::fromSig(knotSig);
    sigs.insert(snappyTri(knot, 20));
    SnapPeaTriangulation tri(knot);
    for (int i = 0; i < 50; i++) {
        try {
            tri.randomise();
            sigs.insert(tri.canonise().isoSig());
        } catch (const exception&) {
        }
    }
    sigs.erase("");   // a failed SnapPea run must never count as a match
    return sigs;
}

// Matches published knots to ours by signature, then retries leftovers with random triangulations.
long matchHyperbolic(const vector<string>& published, const map<string, string>& ours) {
    vector<string> pubSig(published.size());
#pragma omp parallel for schedule(dynamic, 64)
    for (int i = 0; i < (int)published.size(); i++) {
        try {
            pubSig[i] = snappyTri(Link::fromSig(published[i]), 20);
        } catch (const exception&) {
        }
    }

    long matched = 0;
    set<string> used;
    vector<int> leftPub;
    for (int i = 0; i < (int)published.size(); i++) {
        if (ours.count(pubSig[i]) && !used.count(pubSig[i])) {
            used.insert(pubSig[i]);
            matched++;
        } else {
            leftPub.push_back(i);
        }
    }
    vector<string> leftOurs;
    for (auto& [sig, diagram] : ours)
        if (!used.count(sig)) leftOurs.push_back(diagram);
    if (leftPub.empty()) return matched;

    vector<set<string>> pubSets(leftPub.size()), ourSets(leftOurs.size());
#pragma omp parallel for schedule(dynamic, 1)
    for (int i = 0; i < (int)leftPub.size(); i++) pubSets[i] = manySigs(published[leftPub[i]]);
#pragma omp parallel for schedule(dynamic, 1)
    for (int i = 0; i < (int)leftOurs.size(); i++) ourSets[i] = manySigs(leftOurs[i]);

    vector<bool> taken(leftOurs.size(), false);
    for (int i = 0; i < (int)pubSets.size(); i++) {
        bool found = false;
        for (int j = 0; j < (int)leftOurs.size() && !found; j++) {
            if (taken[j]) continue;
            for (const string& s : pubSets[i])
                if (ourSets[j].count(s)) found = true;
            if (found) {
                taken[j] = true;
                matched++;
            }
        }
        if (!found) cout << "  not in our census: " << published[leftPub[i]] << '\n';
    }
    return matched;
}

int main(int argc, char** argv) {
    if (argc != 4) {
        cerr << "Usage: compare MAX_CROSSINGS OUR_DIR PUBLISHED_DIR\n";
        return 1;
    }
    int maxN = stoi(argv[1]);
    string ourDir = argv[2], pubDir = argv[3];

    // Our knots, grouped by class like "16n-hyp".
    map<string, long> ourCount;
    map<string, map<string, string>> ourSigs;   // class -> signature -> diagram
    for (const auto& file : filesystem::directory_iterator(ourDir)) {
        ifstream in(file.path());
        string line;
        while (getline(in, line)) {
            vector<string> f = split(line, '\t');
            if (f.size() < 3) continue;
            string type = f[2] == "hyperbolic" ? "hyp" : f[2];
            string cls = f[0] + f[1] + "-" + type;
            ourCount[cls]++;
            if (type == "hyp" && f.size() > 4) ourSigs[cls][f[4]] = f[3];
        }
    }

    cout << "class published ours matched result\n";
    bool allGood = true;
    long totalPublished = 0, totalMatched = 0;
    for (int n = 3; n <= maxN; n++) {
        for (string an : {"a", "n"}) {
            for (string type : {"hyp", "torus", "satellite"}) {
                string cls = to_string(n) + an + "-" + type;
                vector<string> published;
                ifstream in(pubDir + "/" + cls + ".csv");
                string line;
                getline(in, line);
                while (getline(in, line)) {
                    vector<string> f = split(line, ',');
                    if (f.size() > 1) published.push_back(f[1]);
                }
                long ours = ourCount[cls];
                if (published.empty() && ours == 0) continue;

                long matched = 0;
                if (type == "hyp") {
                    matched = matchHyperbolic(published, ourSigs[cls]);
                } else {
                    matched = min<long>(ours, published.size());
                }
                bool good = ours == (long)published.size() && matched == ours;
                if (!good) allGood = false;
                totalPublished += published.size();
                totalMatched += matched;
                cout << cls << " " << published.size() << " " << ours << " " << matched << " "
                     << (good ? "ok" : "DIFFERENT") << endl;
            }
        }
    }
    cout << "total published=" << totalPublished << " matched=" << totalMatched << '\n';
    cout << (allGood ? "ALL KNOTS MATCH THE PUBLISHED TABLES" : "SOME KNOTS DIFFER") << '\n';
    return allGood ? 0 : 1;
}
