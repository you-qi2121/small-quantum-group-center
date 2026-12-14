#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <numeric>
#include <set>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <vector>

using Integer = int64_t;
using Edge = std::tuple<int64_t, int, int, int>;
using Degrees = std::set<std::pair<int,int>>;

static Integer checked(__int128 value) {
    constexpr Integer bound = std::numeric_limits<Integer>::max();
    if(value < -(__int128)bound || value > bound) throw std::overflow_error("integer coefficient");
    return static_cast<Integer>(value);
}

static Integer common_divisor(const Integer &x,const Integer &y) {
    return std::gcd(x,y);
}

static Integer times(const Integer &x,const Integer &y) {
    return checked((__int128)x*y);
}

static Integer subtract_product(const Integer &x,const Integer &y,const Integer &z) {
    return checked((__int128)x-(__int128)y*z);
}

static Integer mod(Integer v,Integer p) {
    v%=p;
    if(v<0) v+=p;
    return v;
}

static Integer inverse(Integer v,Integer p) {
    Integer a=1,b=0,w=p;
    for(Integer q; w; ) {
        q=v/w;
        Integer r=v-q*w;
        v=w; w=r;
        r=a-q*b;
        a=b; b=r;
    }
    if(v!=1) throw std::runtime_error("noninvertible pivot");
    return mod(a,p);
}

int main(int argc,char** argv) try {
    if(argc!=2 && argc!=3) return 2;
    const std::string mode=argc==3?argv[2]:"rank";
    const bool emit_pivots = mode=="rows";
    if(mode!="rank" && !emit_pivots) return 2;
    const Integer p=std::stoll(argv[1]);
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    int n,m;
    std::size_t nz;
    if(!(std::cin >> n >> m >> nz)||n<0||m<0||p<0||p>2000000000L) return 2;
    std::vector<std::unordered_map<int,Integer>> rows(n);
    std::vector<std::unordered_set<int>> cols(m);
    for(std::size_t t=0;t<nz;t++) {
        int i,j;
        Integer a;
        if(!(std::cin>>i>>j>>a)||i<0||i>=n||j<0||j>=m) return 2;
        if(p) a=mod(a,p);
        if(a && rows[i].emplace(j,a).second) cols[j].insert(i);
    }
    Degrees row_degrees,col_degrees;
    for(int i=0;i<n;i++) if(!rows[i].empty()) row_degrees.emplace(rows[i].size(),i);
    for(int j=0;j<m;j++) if(!cols[j].empty()) col_degrees.emplace(cols[j].size(),j);
    std::size_t rank=0, count=nz;
    std::vector<int> pivots;
    while(!row_degrees.empty() && !col_degrees.empty()) {
        Edge best={std::numeric_limits<int64_t>::max(),0,-1,-1};
        auto candidate=[&](int i,int j,Integer value) {
            auto cost=static_cast<int64_t>(rows[i].size()-1)*(cols[j].size()-1);
            // Among similarly sparse pivots, prefer unit coefficients over Q.
            best=std::min(best,Edge{cost,(p||(value==1||value==-1))?0:1,i,j});
        };
        for(auto it=row_degrees.begin();it!=row_degrees.end() && std::distance(row_degrees.begin(),it)<16;++it) {
            const int i=it->second;
            for(const auto &[j,value]:rows[i]) candidate(i,j,value);
            if(std::get<0>(best)==0 && std::get<1>(best)==0) break;
        }
        if(std::get<0>(best)!=0 || std::get<1>(best)!=0) {
            int scanned=0;
            for(auto it=col_degrees.begin();it!=col_degrees.end() && scanned<16;++it,++scanned) {
                const int j=it->second;
                for(int i:cols[j]) candidate(i,j,rows[i].at(j));
                if(std::get<0>(best)==0 && std::get<1>(best)==0) break;
            }
        }
        const auto [cost,nonunit,i,j]=best;
        if(i<0||j<0) return 3;
        const Integer pivot=rows[i].at(j);
        const Integer inv=(p && rows[i].size()>1 && cols[j].size()>1)?inverse(pivot,p):0;
        row_degrees.erase({rows[i].size(),i});
        for(const auto &[jj,value]:rows[i]) col_degrees.erase({cols[jj].size(),jj});
        const std::vector<int> affected(cols[j].begin(),cols[j].end());
        for(int ii:affected) {
            if(ii==i) continue;
            auto &row=rows[ii];
            row_degrees.erase({row.size(),ii});
            const Integer coeff=row.at(j);
            row.erase(j);
            count--;
            if(rows[i].size()>1) {
                Integer scale=1,multiplier;
                if(p) multiplier=mod(coeff*inv,p);
                else {
                    const Integer g=common_divisor(pivot,coeff);
                    scale=pivot/g;
                    multiplier=coeff/g;
                }
                if(scale!=1) for(auto &[jj,value]:row) value=times(value,scale);
                for(const auto &[jj,value]:rows[i]) {
                    if(jj==j) continue;
                    auto it=row.find(jj);
                    const Integer old=it==row.end()?0:it->second;
                    const Integer result=p?mod(old-multiplier*value,p):
                        subtract_product(old,multiplier,value);
                    if(it!=row.end() && result==0) {
                        cols[jj].erase(ii);
                        row.erase(it); count--;
                    } else if(it==row.end() && result!=0) {
                        cols[jj].insert(ii);
                        row.emplace(jj,result); count++;
                    } else if(it!=row.end()) {
                        it->second=result;
                    }
                }
                if(!p && scale!=1 && !row.empty()) {
                    Integer gcd=0;
                    for(const auto &[jj,value]:row) {
                        gcd=common_divisor(gcd,value);
                        if(gcd==1) break;
                    }
                    if(gcd>1) for(auto &[jj,value]:row) value/=gcd;
                }
            }
            if(!row.empty()) row_degrees.emplace(row.size(),ii);
        }
        for(const auto &[jj,value]:rows[i]) {
            if(jj==j) continue;
            cols[jj].erase(i);
            if(!cols[jj].empty()) col_degrees.emplace(cols[jj].size(),jj);
        }
        count-=rows[i].size();
        rows[i].clear();
        cols[j].clear();
        ++rank;
        if(emit_pivots) pivots.push_back(i);
        if(count>18000000) throw std::runtime_error("elimination fill limit");
        if(rank%5000==0) std::cerr<<"PIVOTS "<<rank<<" NONZEROS "<<count<<" COST "<<cost<<"\n";
    }
    std::cout<<rank<<"\n";
    if(emit_pivots) {
        for(int i:pivots) std::cout<<i<<" ";
        std::cout<<"\n";
    }
} catch(const std::exception& e) {
    std::cerr<<e.what()<<"\n";
    return 4;
}
