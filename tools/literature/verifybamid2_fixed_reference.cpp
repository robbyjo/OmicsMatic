// SPDX-License-Identifier: GPL-3.0-or-later
// Link this driver to the unmodified v2.0.1 author sources. Arguments are BED, UD,
// mu, original .Pileup, depth policy, contaminant PCs, intended PCs and output TSV.
#include "ContaminationEstimator.h"
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>

static std::vector<double> coordinates(const char* value) {
    std::vector<double> result;
    std::istringstream in(value);
    std::string token;
    while (std::getline(in, token, ',')) result.push_back(std::stod(token));
    return result;
}

int main(int argc, char** argv) {
    if (argc != 9) return 2;
    auto c=coordinates(argv[6]), i=coordinates(argv[7]);
    if (c.empty() || c.size()!=i.size()) return 2;
    ContaminationEstimator model(c.size(),argv[1],1,0.0001);
    model.ReadMatrixUD(argv[2]);
    model.ReadMean(argv[3]);
    model.ReadPileup(argv[4]);
    model.isSanityCheckDisabled=std::string(argv[5])=="all";
    if (!model.isSanityCheckDisabled && !model.IsSanityCheckOK()) return 3;
    std::ofstream out(argv[8]);
    out<<"alpha\tnegative_log_likelihood\n"<<std::setprecision(17);
    for (int n=0;n<=100;n++) {
        double alpha=n/100.0;
        out<<alpha<<"\t"<<-model.fn.ComputeMixLLKs(c,i,alpha)<<"\n";
    }
    return out ? 0 : 2;
}
