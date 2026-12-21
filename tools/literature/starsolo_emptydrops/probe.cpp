// Test scaffolding for the pinned 2.7.9a EmptyDrops_CR statistical routine.
// Feed only the generated, bounded controls from verify_emptydrops.py.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <iomanip>
#include <numeric>
#include <random>
#include <vector>
#include <map>
#include <cmath>
using namespace std;
using uint32=uint32_t;
using int64=int64_t;
using uint64=uint64_t;
struct AmbientConfig {
    uint32 indMin, indMax, umiMin, candMaxN, simN;
    double umiMinFracMedian, FDR;
};
struct Settings {
    struct { AmbientConfig eDcr; } cellFilter;
    struct { struct { unsigned main=1; } countInd; } umiDedup;
};
struct Log { ostream& logMain=cerr; };
struct SoloFeature {
    Settings pSolo;
    struct { unsigned nCellsSimple=0; vector<bool> filtVecBool; } filteredCells;
    unsigned nCB=0,featuresNumber,countMatStride=2;
    vector<unsigned> countCellGeneUMIindex,nGenePerCB,countCellGeneUMI,nUMIperCB,nUMIperCBsorted;
    Log logger;
    struct { Log* inOut; } P{&logger};
    void emptyDrops_CR();
};
string timeMonthDayTime(time_t) { return ""; }

int main() {
    SoloFeature x;
    auto& a=x.pSolo.cellFilter.eDcr;
    unsigned columns, entries;
    double expected, percentile, ratio;
    cin >> expected >> percentile >> ratio >> a.indMin >> a.indMax >> a.umiMin
        >> a.umiMinFracMedian >> a.candMaxN >> a.FDR >> a.simN;
    cin >> x.featuresNumber >> columns >> entries;
    map<unsigned,map<unsigned,unsigned>> cells;
    for (unsigned i=0;i<entries;i++) {
        unsigned g,b,n;
        if (!(cin>>g>>b>>n) || !g || g>x.featuresNumber || !b || b>columns || !n) return 2;
        cells[b][g-1]=n;
    }
    for (auto &cell:cells) {
        x.nGenePerCB.push_back(cell.second.size());
        x.countCellGeneUMIindex.push_back(x.countCellGeneUMI.size());
        unsigned total=0;
        for (auto& p:cell.second) {
            x.countCellGeneUMI.push_back(p.first);
            x.countCellGeneUMI.push_back(p.second);
            total+=p.second;
        }
        x.nUMIperCB.push_back(total);
        x.nCB++;
    }
    x.nUMIperCBsorted=x.nUMIperCB;
    sort(x.nUMIperCBsorted.rbegin(),x.nUMIperCBsorted.rend());
    auto robust=x.nUMIperCBsorted.at(min(x.nCB-1,unsigned(round(expected*(1-percentile)))));
    unsigned cutoff=max(1U,unsigned(round(robust/ratio)));
    for (auto n:x.nUMIperCB) {
        x.filteredCells.filtVecBool.push_back(n>=cutoff);
        if (n>=cutoff) ++x.filteredCells.nCellsSimple;
    }
    if (x.nCB>a.indMin && x.filteredCells.nCellsSimple>=x.nCB) return 2;
    cout<<setprecision(17);
    x.emptyDrops_CR();
    unsigned index=0;
    for (auto& cell:cells) {
        if (x.filteredCells.filtVecBool[index]) cout<<"cell "<<cell.first-1<<"\n";
        ++index;
    }
}
