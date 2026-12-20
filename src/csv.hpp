#pragma once
#include <algorithm>
#include <charconv>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>
#include <vector>

namespace eon::wave::csv {
using Row = std::vector<std::string>;
template<class T=double> T number(const std::string& value) {
    T v{};
    auto end=value.data()+value.size();
    auto [p,ec]=std::from_chars(value.data(),end,v);
    if (ec!=std::errc{} || p!=end || !std::isfinite(static_cast<double>(v)))
        throw std::invalid_argument("invalid number: "+value);
    return v;
}

struct Csv {
    std::ifstream input;
    Row header;
    static Row split(std::string line) {
        if (!line.empty() && line.back()=='\r') line.pop_back();
        Row row;
        std::size_t pos=0;
        for (;;) {
            auto end=line.find(',',pos);
            row.push_back(line.substr(pos,end-pos));
            if (end==std::string::npos) return row;
            pos=end+1;
        }
    }
    template<class Path>
    explicit Csv(const Path& path): input(path) {
        std::string line;
        if (!std::getline(input,line)) {
            const auto name=std::filesystem::path(path).u8string();
            throw std::runtime_error("cannot read "+std::string(name.begin(),name.end()));
        }
        header=split(line);
        auto names=header;
        std::sort(names.begin(),names.end());
        if (names.front().empty() || std::adjacent_find(names.begin(),names.end())!=names.end())
            throw std::invalid_argument("empty or duplicate CSV column");
    }
    bool read(Row& row) {
        std::string line;
        if (!std::getline(input,line)) {
            if (input.bad()) throw std::runtime_error("CSV read failed");
            return false;
        }
        row=split(line);
        if (row.size()!=header.size()) throw std::invalid_argument("CSV width mismatch");
        return true;
    }
};

inline std::ofstream output(const std::filesystem::path& path) {
    std::ofstream out;
    out.exceptions(std::ios::failbit|std::ios::badbit);
    out.open(path);
    out<<std::setprecision(17);
    return out;
}
} // namespace eon::wave::csv
