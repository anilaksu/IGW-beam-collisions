// params.hpp -- minimal "key = value" input-file reader.
// Lines starting with '#' are comments. Keys are case-sensitive.
#pragma once
#include <map>
#include <string>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <vector>

class Params {
public:
    explicit Params(const std::string& file) {
        std::ifstream in(file);
        if (!in) throw std::runtime_error("cannot open input file " + file);
        std::string line;
        while (std::getline(in, line)) {
            auto h = line.find('#');
            if (h != std::string::npos) line = line.substr(0, h);
            auto e = line.find('=');
            if (e == std::string::npos) continue;
            std::string k = trim(line.substr(0, e)), v = trim(line.substr(e + 1));
            if (!k.empty()) kv_[k] = v;
        }
    }
    bool has(const std::string& k) const { return kv_.count(k) > 0; }
    double num(const std::string& k) const {
        auto it = kv_.find(k);
        if (it == kv_.end()) throw std::runtime_error("missing input key: " + k);
        return std::stod(it->second);
    }
    double num(const std::string& k, double def) const { return has(k) ? num(k) : def; }
    int integer(const std::string& k) const { return static_cast<int>(num(k)); }
    int integer(const std::string& k, int def) const { return has(k) ? integer(k) : def; }
    std::string str(const std::string& k, const std::string& def) const {
        auto it = kv_.find(k); return it == kv_.end() ? def : it->second;
    }
    std::vector<double> list(const std::string& k) const {   // comma/space separated
        std::vector<double> out;
        if (!has(k)) return out;
        std::string s = kv_.at(k);
        for (auto& c : s) if (c == ',') c = ' ';
        std::istringstream is(s); double x;
        while (is >> x) out.push_back(x);
        return out;
    }
    const std::map<std::string, std::string>& all() const { return kv_; }
private:
    static std::string trim(const std::string& s) {
        auto a = s.find_first_not_of(" \t\r"), b = s.find_last_not_of(" \t\r");
        return a == std::string::npos ? "" : s.substr(a, b - a + 1);
    }
    std::map<std::string, std::string> kv_;
};
