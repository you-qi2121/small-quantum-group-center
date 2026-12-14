#include <iostream>
#include <givaro/zring.h>
#include <fflas-ffpack/fflas-ffpack.h>
#include <givaro/modular-balanced.h>
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <set>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#ifdef D4_BIGINT
#include <gmpxx.h>
using Integer = mpz_class;
#else
using Integer = int64_t;
#endif
using Edge = std::tuple<int64_t, int, int, int>;
using Degrees = std::set<std::pair<int,int>>;

#ifndef D4_BIGINT
static Integer checked(__int128 value) {
    constexpr Integer bound = std::numeric_limits<Integer>::max();
    if(value < -(__int128)bound || value > bound) throw std::overflow_error("integer coefficient");
    return static_cast<Integer>(value);
}
#endif

static Integer common_divisor(const Integer &x,const Integer &y) {
#ifdef D4_BIGINT
    Integer value;
    mpz_gcd(value.get_mpz_t(),x.get_mpz_t(),y.get_mpz_t());
    return value;
#else
    return std::gcd(x,y);
#endif
}

static Integer times(const Integer &x,const Integer &y) {
#ifdef D4_BIGINT
    return x*y;
#else
    return checked((__int128)x*y);
#endif
}

static Integer subtract_product(const Integer &x,const Integer &y,const Integer &z) {
#ifdef D4_BIGINT
    Integer value=x;
    mpz_submul(value.get_mpz_t(),y.get_mpz_t(),z.get_mpz_t());
    return value;
#else
    return checked((__int128)x-(__int128)y*z);
#endif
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
    const bool emit_kernel = mode=="kernel";
    if(mode!="rank" && !emit_pivots && !emit_kernel) return 2;
#ifdef D4_BIGINT
    const Integer p(argv[1]);
#else
    const Integer p=std::stoll(argv[1]);
#endif
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    int n,m;
    std::size_t nz;
    if(!(std::cin >> n >> m >> nz)||n<0||m<0||p<0||(emit_kernel && p<=1)) return 2;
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
    struct Step { int column; Integer factor; std::vector<std::pair<int,Integer>> terms; };
    std::vector<Step> steps;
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
        if(emit_kernel) {
            Step step{j,inverse(pivot,p),{}};
            step.terms.reserve(rows[i].size()-1);
            for(const auto &[k,a]:rows[i]) if(k!=j) step.terms.emplace_back(k,a);
            steps.push_back(std::move(step));
        }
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
        const auto height=row_degrees.size(), width=col_degrees.size();
        const auto limit=std::getenv("BGG_DENSE_LIMIT")?std::stoull(std::getenv("BGG_DENSE_LIMIT")):22000;
        if(p>2 && p<512 && !emit_kernel && height && width
            && width<=limit && (cost>=12000 || count>=6500000)) {
            std::vector<int> remaining_cols(m,-1);
            int jj=0;
            for(const auto &[degree,column]:col_degrees) remaining_cols[column]=jj++;
            Givaro::ModularBalanced<float> field(p);
            std::vector<int> pending;
            pending.reserve(height);
            for(const auto &[degree,row]:row_degrees) pending.push_back(row);
            std::mt19937 rng(417293);
            std::shuffle(pending.begin(),pending.end(),rng);
            const char *target_value=std::getenv(emit_pivots?"BGG_INCOMING_TARGET":"BGG_MODULAR_TARGET");
            const auto target=target_value?std::stoull(target_value):rank+width;
            std::cerr<<"DENSE RESIDUAL "<<rank<<" "<<height<<" "<<width<<" "<<count<<"\n";
            cols.clear();
            row_degrees.clear();
            col_degrees.clear();
            if(!emit_pivots) {
                const std::size_t nrows=std::min(height,width+128);
                std::vector<float> dense(nrows*width,0);
                std::size_t i=0;
                for(int row:pending) {
                    const auto initial=i++;
                    for(int copy=0;copy<(height<=nrows?1:8);++copy) {
                        const auto r=height<=nrows?initial:rng()%nrows;
                        const auto scale=copy?Integer(1+rng()%(p-1)):Integer(1);
                        for(const auto &[column,value]:rows[row]) {
                            auto &x=dense[r*width+remaining_cols[column]];
                            field.init(x, static_cast<Integer>(x)+scale*value);
                        }
                    }
                }
                rows.clear();
                for(auto &x:dense) field.reduce(x);
                const auto size=FFPACK::Rank(field,nrows,width,dense.data(),width);
                std::cerr<<"DENSE SKETCH RANK "<<size<<" TARGET "<<(target-rank)<<"\n";
                std::cout<<rank+size<<"\n";
                return 0;
            }
            std::vector<int> basis;
            std::size_t cursor=0;
            while(cursor<pending.size() && rank+basis.size()<target && basis.size()<width) {
                const auto batch=std::min(pending.size()-cursor,
                    basis.empty()?width+128:std::max<std::size_t>(512,width/4));
                basis.insert(basis.end(),pending.begin()+cursor,pending.begin()+cursor+batch);
                cursor+=batch;
                std::vector<float> dense(basis.size()*width,0);
                for(std::size_t i=0;i<basis.size();++i)
                    for(const auto &[column,value]:rows[basis[i]])
                        field.init(dense[i*width+remaining_cols[column]],value);
                std::size_t *profile=nullptr;
                const auto size=FFPACK::RowRankProfile(field,basis.size(),width,dense.data(),width,
                                                        profile,FFPACK::FfpackTileRecursive);
                std::vector<int> next;
                next.reserve(size);
                for(std::size_t i=0;i<size;++i) next.push_back(basis[profile[i]]);
                FFLAS::fflas_delete(profile);
                basis.swap(next);
                std::cerr<<"DENSE PROFILE "<<cursor<<" "<<basis.size()<<"\n";
            }
            std::cout<<(rank+basis.size())<<"\n";
            for(int i:pivots) std::cout<<i<<" ";
            for(int i:basis) std::cout<<i<<" ";
            std::cout<<"\n";
            return 0;
        }
        if(count>35000000) throw std::runtime_error("elimination fill limit");
        if(rank%5000==0) std::cerr<<"PIVOTS "<<rank<<" NONZEROS "<<count<<" COST "<<cost<<"\n";
    }
    std::cout<<rank<<"\n";
    if(emit_pivots) {
        for(int i:pivots) std::cout<<i<<" ";
        std::cout<<"\n";
    }
    if(emit_kernel) {
        std::vector<bool> eliminated(m,false);
        for(const auto &step:steps) eliminated[step.column]=true;
        const auto nullity=m-rank;
        std::cout<<nullity<<"\n";
        if(nullity*m>12000000) throw std::runtime_error("kernel output limit");
        std::vector<Integer> solved(nullity*m,0);
        std::size_t free=0;
        for(int j=0;j<m;j++) if(!eliminated[j]) {
            std::cout<<j<<" ";
            solved[j*nullity+free++]=1;
        }
        std::cout<<"\n";
        for(auto step=steps.rbegin();step!=steps.rend();++step) {
            for(const auto &[j,a]:step->terms) {
                const auto source=j*nullity;
                const auto target=step->column*nullity;
                for(std::size_t k=0;k<nullity;k++)
                    solved[target+k]=mod(solved[target+k]-a*solved[source+k],p);
            }
            for(std::size_t k=0;k<nullity;k++)
                solved[step->column*nullity+k]=mod(solved[step->column*nullity+k]*step->factor,p);
        }
        for(int row=0;row<m;row++) {
            for(std::size_t k=0;k<nullity;k++) std::cout<<solved[row*nullity+k]<<" ";
            std::cout<<"\n";
        }
    }
} catch(const std::exception& e) {
    std::cerr<<e.what()<<"\n";
    return 4;
}
