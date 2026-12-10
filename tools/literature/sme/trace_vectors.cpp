// SPDX-License-Identifier: GPL-3.0-or-later
// Emit the Gaussian vectors drawn by SME 0.0.1 before applying its phenotype mask.
#include <boost/random/mersenne_twister.hpp>
#include <boost/random/normal_distribution.hpp>
#include <boost/random/variate_generator.hpp>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

int main(int argc, char **argv) {
    if (argc != 4) {
        std::cerr << "Usage: trace_vectors FAM SEED VECTOR_COUNT > traces.tsv\n";
        return 2;
    }
    try {
        std::ifstream fam(argv[1]);
        if (!fam) throw std::runtime_error("Cannot read FAM");
        const std::uint64_t seed = std::stoull(argv[2]);
        const int count = std::stoi(argv[3]);
        if (seed > 2147483647 || count < 1) throw std::runtime_error("Use a nonnegative signed R integer seed and a positive vector count");
        std::vector<std::pair<std::string, std::string>> ids;
        std::string line;
        while (std::getline(fam, line)) {
            std::istringstream fields(line);
            std::string fid, iid;
            if (!(fields >> fid >> iid)) throw std::runtime_error("Expected FID and IID in each FAM row");
            ids.emplace_back(fid, iid);
        }
        if (ids.empty()) throw std::runtime_error("Empty FAM");
        boost::mt19937 engine(static_cast<std::uint32_t>(seed));
        boost::normal_distribution<> standard(0.0, 1.0);
        boost::variate_generator<boost::mt19937&, boost::normal_distribution<>> gaussian(engine, standard);
        std::vector<std::vector<double>> vectors(count, std::vector<double>(ids.size()));
        for (auto &v : vectors) for (double &entry : v) entry = gaussian();
        std::cout << "FID\tIID";
        for (int i = 0; i < count; ++i) std::cout << "\tz" << i + 1;
        std::cout << '\n' << std::setprecision(std::numeric_limits<double>::max_digits10);
        for (std::size_t i = 0; i < ids.size(); ++i) {
            std::cout << ids[i].first << '\t' << ids[i].second;
            for (const auto &v : vectors) std::cout << '\t' << v[i];
            std::cout << '\n';
        }
        return std::cout ? 0 : 2;
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 2;
    }
}
