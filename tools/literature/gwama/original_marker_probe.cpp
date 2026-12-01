// Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
// Links the unmodified original public marker API; no upstream file is patched.
#include "marker.h"
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>

int main() {
    std::ofstream errors("probe.err.log"), log("probe.log");
    std::string id;
    int binary, random, count;
    double lambda;
    std::cout << std::setprecision(17);
    while (std::cin >> id >> binary >> random >> lambda >> count) {
        if (count < 1 || count > 100000) return 2;
        global g;
        g._binaryTrait = binary != 0;
        g._randomEffect = random != 0;
        g._studyCount = count;
        for (int i = 0; i < count; ++i) g.studyList.push_back("study" + std::to_string(i));
        marker m(id, count);
        problem problems;
        for (int i = 0; i < count; ++i) {
            double first, second;
            if (!(std::cin >> first >> second)) return 2;
            double b = binary ? std::log(first) : first;
            double s = binary ? (std::log(first) - std::log(second)) / 1.96 : second;
            if (m.addCohort(i, g, 1, 1, id, "A", "G", 0.25, true, b, s, false, 100,
                            errors, log, problems) != 0) return 2;
        }
        if (random && !m.doRandom(g)) return 2;
        double p = m.pValue(lambda, random != 0);
        double or_value = m.OR(random != 0), low_or = m.Lower95OR(random != 0);
        std::cout << id << '\t' << m._studyCount << '\t' << m.sumBeta(random != 0)
            << '\t' << m.sumSE(random != 0) << '\t' << m.Lower95Beta(random != 0)
            << '\t' << m.Upper95Beta(random != 0) << '\t' << m.z(random != 0)
            << '\t' << p << '\t' << -std::log10(p) << '\t' << m.qStatistic()
            << '\t' << m.qPValue() << '\t' << m.i2() << '\t' << or_value
            << '\t' << (or_value - low_or) / 1.96 << '\t' << low_or
            << '\t' << m.Upper95OR(random != 0) << '\n';
    }
    return std::cin.eof() ? 0 : 2;
}
