#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <algorithm>
#include <sys/resource.h>

// An analytic calibration field for the uniform reference experiment only.
static double calibration(double a, double d, double t, double x, double y) {
    (void)x; (void)y; (void)t; (void)d;
    const double pi = std::acos(-1.0);
    return a*std::sin(pi*x)*std::sin(pi*y)*std::cos(std::sqrt(2.0)*pi*d*t);
}

int main(int argc,char** argv) {
    if (argc!=2) return 2;
    std::ifstream input(argv[1]);
    std::string line;
    if (!std::getline(input,line) || line!="a,d,t,x,y,reference") return 3;
    std::size_t count=0;
    double max_error=0.0, sum=0.0, energy=0.0;
    double minimum=std::numeric_limits<double>::infinity();
    double maximum=-minimum;
    while (std::getline(input,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream record(line);
        double a,d,t,x,y,expected;
        if (!(record>>a>>d>>t>>x>>y>>expected) || d<=0 || t<0) return 4;
        const double actual=calibration(a,d,t,x,y);
        if (!std::isfinite(actual) || std::abs(actual-expected)>1e-12) return 5;
        max_error=std::max(max_error,std::abs(actual-expected));
        minimum=std::min(minimum,actual); maximum=std::max(maximum,actual);
        sum+=actual; energy+=actual*actual; ++count;
    }
    if(count!=289) return 6;
    struct rusage usage{}; getrusage(RUSAGE_SELF,&usage);
    std::cout<<std::setprecision(12)<<"points="<<count<<" min="<<minimum<<" max="<<maximum
             <<" mean="<<sum/count<<" rms="<<std::sqrt(energy/count)<<" max_error="<<max_error<<'\n';
    std::cout<<"peak_rss_kib="<<usage.ru_maxrss<<'\n';
}
