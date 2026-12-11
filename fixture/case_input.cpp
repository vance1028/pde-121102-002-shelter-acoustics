#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

static std::vector<std::string> fields(const std::string& line) {
    std::vector<std::string> result;
    std::istringstream input(line);
    std::string value;
    while (std::getline(input,value,',')) result.push_back(value);
    return result;
}

int main(int argc,char**argv) {
    if(argc!=3) return 2;
    const std::string wanted=argv[2];
    std::ifstream input(argv[1]); std::string line;
    if(!std::getline(input,line)) return 3;
    const auto header=fields(line);
    const auto low=std::find(header.begin(),header.end(),"lo");
    const auto high=std::find(header.begin(),header.end(),"hi");
    if(low==header.end() || high==header.end()) return 4;
    const auto i_low=static_cast<std::size_t>(low-header.begin());
    const auto i_high=static_cast<std::size_t>(high-header.begin());
    int count=0,uncertainty=0;
    while(std::getline(input,line)) {
        const auto row=fields(line);
        if(row.size()!=header.size()) return 5;
        if(row[0]!=wanted) continue;
        for(std::size_t j=2;j<row.size();++j) {
            if(header[j]=="unit") continue;
            std::size_t n=0;
            const auto value=std::stod(row[j],&n);
            if(n!=row[j].size() || !std::isfinite(value)) return 6;
        }
        const double lo=std::stod(row[i_low]);
        const double hi=std::stod(row[i_high]);
        if(lo>hi) return 7;
        ++count;
        if(hi>lo) ++uncertainty;
        std::cout<<"input_kind="<<row[1]<<" bounds="<<std::setprecision(8)<<lo<<","<<hi<<'\n';
    }
    if(count==0) return 8;
    std::cout<<"scenario="<<wanted<<" records="<<count<<" interval_records="<<uncertainty<<'\n';
}
