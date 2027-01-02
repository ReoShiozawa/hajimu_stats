#include "common.hpp"
#include "numeric.hpp"
#include <numeric>
#include <random>
#include <boost/math/distributions/normal.hpp>
#include <boost/math/distributions/students_t.hpp>
#include <boost/math/distributions/chi_squared.hpp>
#include <boost/math/distributions/fisher_f.hpp>
#include <boost/math/distributions/binomial.hpp>
#include <boost/math/distributions/poisson.hpp>

namespace {
namespace bm = boost::math;
using Vec = vector<double>;

double finiteResult(double x) {
    check(isfinite(x),"計算範囲を超えました");
    return x;
}
Value number(double x) { return hajimu_number(finiteResult(x)); }
Value arrayResult(const Vec& data) {
    for (double x:data) finiteResult(x);
    auto v=hajimu_array();
    for (double x:data) hajimu_array_push(&v,hajimu_number(x));
    return v;
}
Vec sample(const Value& v,int minimum=1) {
    int n=vectorLength(v);
    check(n>=minimum,"標本数が不足しています");
    Vec x(n);
    for(int i=0;i<n;++i) x[i]=element(v,i);
    return x;
}
vector<Vec> groups(const Value& v) {
    vector<Vec> rows;
    if(v.type==VALUE_MATRIX) {
        auto& m=v.matrix;
        check(m.rows>=2 && m.cols>0,"行列のサイズが不正です");
        for(int i=0;i<m.rows;++i) {
            Vec row(m.cols);
            for(int j=0;j<m.cols;++j) row[j]=matrixElement(v,i,j);
            rows.push_back(std::move(row));
        }
    } else {
        check(len(v)>=2,"2群以上が必要です");
        for(int i=0;i<len(v);++i) rows.push_back(sample(at(v,i)));
    }
    return rows;
}
double prob(double p,bool open=false) {
    check(open ? p>0 && p<1 : p>=0 && p<=1,"確率の範囲外です");
    return p;
}
double tail(const Value& v) { return (1-prob(num(v),true))/2; }

// 大きな共通オフセットを除いてから平均・偏差を計算する。
struct Sum {
    double s=0, correction=0;
    void add(double x) {
        double t=s+x;
        correction+=abs(s)>=abs(x) ? (s-t)+x : (x-t)+s;
        s=t;
    }
    double get() const { return finiteResult(s+correction); }
};
// 平均だけを求める場合は偏差平方和のオーバーフローに依存させない。
double average(const Vec& x) {
    Sum total;
    for(double v:x) total.add(v);
    if(isfinite(total.s+total.correction)) return total.get()/x.size();
    Sum scaled;
    for(double v:x) scaled.add(v/x.size());
    return scaled.get();
}
struct Moments {
    double n,base,offset,ss;
    explicit Moments(const Vec& x):n(x.size()),base(x.front()) {
        Sum total;
        for(double v:x) total.add(v-base);
        offset=total.get()/n;
        Sum squares;
        for(double v:x) {
            double d=center(v);
            squares.add(d*d);
        }
        ss=squares.get();
    }
    double center(double v) const { return (v-base)-offset; }
    double mean() const { return base+offset; }
    double var() const {
        check(n>1,"標本数が不足しています");
        return ss/(n-1);
    }
    double se() const { return sqrt(var()/n); }
};
double quant(const Vec& sorted,double p) {
    double t=prob(p)*(sorted.size()-1);
    size_t i=size_t(t);
    return i+1==sorted.size() ? sorted[i] : sorted[i]*(1-(t-i))+sorted[i+1]*(t-i);
}
Value percentile(int,Args a) {
    auto x=sample(a[0]);
    sort(x.begin(),x.end());
    return number(quant(x,num(a[1])));
}
Value summary(int,Args a) {
    auto x=sample(a[0],2);
    Moments m(x);
    sort(x.begin(),x.end());
    return arrayResult({m.n,average(x),sqrt(m.var()),x.front(),quant(x,.25),quant(x,.5),quant(x,.75),x.back()});
}
Value median(int,Args a) {
    auto x=sample(a[0]);
    sort(x.begin(),x.end());
    return number(quant(x,.5));
}
Value iqr(int,Args a) {
    auto x=sample(a[0]);
    sort(x.begin(),x.end());
    return number(quant(x,.75)-quant(x,.25));
}
Value mad(int,Args a) {
    auto x=sample(a[0]);
    sort(x.begin(),x.end());
    double mid=quant(x,.5);
    for(double& v:x) v=abs(v-mid);
    sort(x.begin(),x.end());
    return number(quant(x,.5));
}
template<int power> Value shape(int,Args a) {
    auto x=sample(a[0],power);
    Moments m(x);
    double sd=sqrt(m.var()),n=m.n;
    check(sd>0,"定数列では未定義です");
    Sum sum;
    for(double v:x) {
        double z=m.center(v)/sd;
        sum.add(power==3 ? z*z*z : z*z*z*z);
    }
    if constexpr(power==3) return number(n*sum.get()/((n-1)*(n-2)));
    return number((n*(n+1)*sum.get()/(n-1)-3*(n-1)*(n-1))/((n-2)*(n-3)));
}
Value zscores(int,Args a) {
    auto x=sample(a[0],2);
    Moments m(x);
    double sd=sqrt(m.var());
    check(sd>0,"標準偏差がゼロです");
    for(double& v:x) v=m.center(v)/sd;
    return arrayResult(x);
}
vector<size_t> order(const Vec& x) {
    vector<size_t> ix(x.size());
    iota(ix.begin(),ix.end(),size_t(0));
    sort(ix.begin(),ix.end(),[&](size_t i,size_t j){return x[i]<x[j];});
    return ix;
}
Vec ranks(const Vec& x) {
    auto ix=order(x);
    Vec result(x.size());
    for(size_t i=0,j;i<x.size();i=j) {
        j=i+1;
        while(j<x.size() && x[ix[j]]==x[ix[i]]) ++j;
        for(size_t k=i;k<j;++k) result[ix[k]]=(i+j+1)*.5;
    }
    return result;
}
template<int mode> Value association(int,Args a) {
    auto x=sample(a[0],2),y=sample(a[1],2);
    check(x.size()==y.size(),"標本数の不一致");
    if constexpr(mode==2) {x=ranks(x); y=ranks(y);}
    Moments u(x),v(y);
    Sum xy;
    for(size_t i=0;i<x.size();++i) xy.add(u.center(x[i])*v.center(y[i]));
    if constexpr(mode==0) return number(xy.get()/(u.n-1));
    check(u.ss>0 && v.ss>0,"定数列の相関は未定義です");
    double r=clamp(xy.get()/sqrt(u.ss)/sqrt(v.ss),-1.,1.);
    if constexpr(mode==3) {
        check(u.n>2,"相関検定は3組以上必要です");
        double p=bm::ibeta((u.n-2)/2,.5,(1-abs(r))*(1+abs(r)));
        return arrayResult({r,u.n-2,p});
    }
    return number(r);
}

Value tResult(double diff,double se,double df) {
    check(se>0 && df>0,"標準誤差または自由度が不正です");
    double t=finiteResult(diff/se);
    return arrayResult({t,df,2*bm::cdf(bm::complement(bm::students_t(df),abs(t)))});
}
Value oneSample(int,Args a) {
    Moments m(sample(a[0],2));
    // 帰無平均を先に引き、大きな共通部分への加算による桁落ちを避ける。
    return tResult(-m.center(num(a[1])),m.se(),m.n-1);
}
Moments differences(Args a) {
    auto x=sample(a[0],2),y=sample(a[1],2);
    check(x.size()==y.size(),"ペア数の不一致");
    for(size_t i=0;i<x.size();++i) x[i]-=y[i];
    return Moments(x);
}
Value paired(int,Args a) {
    auto d=differences(a);
    return tResult(-d.center(0),d.se(),d.n-1);
}
Value interval(double center,double width) {
    return arrayResult({center-width,center+width});
}
Value tInterval(double center,double se,double df,double alpha) {
    return interval(center,se*bm::quantile(bm::complement(bm::students_t(df),alpha)));
}
Value meanCI(int,Args a) {
    Moments m(sample(a[0],2));
    return tInterval(m.mean(),m.se(),m.n-1,tail(a[1]));
}

// 帳票用に、欠損・単位・標本ばらつき・計器刻みを混同しない固定契約。
Value measurementSummary(int,Args a){
    auto unit=str(a[1]);check(!unit.empty()&&unit.size()<=64,"単位ラベルは1〜64バイトです");
    const auto confidence=prob(num(a[2]),true);
    const bool hasResolution=a[3].type!=VALUE_NULL;
    const double resolution=hasResolution?num(a[3]):0.;
    check(!hasResolution||resolution>0,"計器の刻みは正の値です");
    int n=vectorLength(a[0]);check(n>=0&&n<=1000000,"測定数の上限です");
    Vec valid;valid.reserve(n);
    for(int i=0;i<n;++i){
        if(a[0].type==VALUE_ARRAY&&at(a[0],i).type==VALUE_NULL)continue;
        valid.push_back(element(a[0],i));
    }
    Vec measurements,ci;
    if(!valid.empty()){
        double avg=average(valid);
        sort(valid.begin(),valid.end());
        measurements={avg,0,valid.front(),quant(valid,.25),quant(valid,.5),quant(valid,.75),valid.back(),0};
        if(valid.size()>1){
            // Keep squared deviations and the t interval in scaled units until final rounding.
            int exponent=0;
            frexp(max(abs(valid.front()),abs(valid.back())),&exponent);
            for(double& x:valid) x=scalbn(x,-exponent);
            Moments m(valid);
            measurements[1]=scalbn(sqrt(m.var()),exponent);
            measurements[7]=scalbn(m.se(),exponent);
            double center=scalbn(avg,-exponent);
            double width=m.se()*bm::quantile(bm::complement(bm::students_t(m.n-1),(1-confidence)/2));
            ci={confidence,finiteResult(scalbn(center-width,exponent)),finiteResult(scalbn(center+width,exponent))};
        }
        for(double x:measurements)finiteResult(x);
    }
    // 値を全て確認してから返却配列を構築する。
    auto out=hajimu_array();
    hajimu_array_push(&out,textValue(unit));
    hajimu_array_push(&out,hajimu_number(n));
    hajimu_array_push(&out,hajimu_number(valid.size()));
    hajimu_array_push(&out,hajimu_number(n-valid.size()));
    if(valid.empty())hajimu_array_push(&out,hajimu_null());
    else{
        auto values=hajimu_array();
        for(size_t i=0;i<measurements.size();++i)
            hajimu_array_push(&values,valid.size()==1&&(i==1||i==7)?hajimu_null():hajimu_number(measurements[i]));
        hajimu_array_push(&out,values);
    }
    hajimu_array_push(&out,ci.empty()?hajimu_null():arrayResult(ci));
    hajimu_array_push(&out,hasResolution?arrayResult({resolution,resolution/2}):hajimu_null());
    return out;
}
Value pairedCI(int,Args a) {
    auto m=differences(a);
    return tInterval(m.mean(),m.se(),m.n-1,tail(a[2]));
}
Value welch(int argc,Args a) {
    Moments u(sample(a[0],2)),v(sample(a[1],2));
    double x=u.var()/u.n,y=v.var()/v.n,s=finiteResult(x+y);
    check(s>0,"標準誤差がゼロです");
    double df=1/((x/s)*(x/s)/(u.n-1)+(y/s)*(y/s)/(v.n-1));
    double diff=(u.base-v.base)+(u.offset-v.offset);
    return argc==2 ? tResult(diff,sqrt(s),df) : tInterval(diff,sqrt(s),df,tail(a[2]));
}
Value wilson(int,Args a) {
    int n=integer(a[1],1);
    double p=double(integer(a[0],0,n))/n;
    double z=bm::quantile(bm::complement(bm::normal(),tail(a[2])));
    double w=z*z/n;
    double mid=(p+w/2)/(1+w),delta=z*sqrt((p*(1-p)+w/4)/n)/(1+w);
    return arrayResult({p==0?0:mid-delta,p==1?1:mid+delta});
}

double countValue(double x) {
    check(x>=0 && trunc(x)==x && x<=9007199254740991.,"非負の整数度数が必要です");
    return x;
}
Value signTest(int,Args a) {
    auto x=sample(a[0]),y=sample(a[1]);
    check(x.size()==y.size(),"ペア数の不一致");
    int pos=0,neg=0;
    for(size_t i=0;i<x.size();++i) {
        pos+=x[i]>y[i];
        neg+=x[i]<y[i];
    }
    check(pos+neg>0,"全ての差がゼロです");
    double p=2*bm::cdf(bm::binomial(pos+neg,.5),min(pos,neg));
    return arrayResult({double(pos),double(neg),min(1.,p)});
}

Value fisherExact(int,Args a) {
    const auto& table=a[0];
    if(table.type==VALUE_MATRIX) {
        check(table.matrix.rows==2 && table.matrix.cols==2,"2行2列の表が必要です");
    } else {
        check(len(table)==2 && vectorLength(at(table,0))==2 && vectorLength(at(table,1))==2,
              "2行2列の表が必要です");
    }
    auto rows=groups(table);
    double total=0;
    for(auto& row:rows) for(double x:row) total+=countValue(x);
    check(total<=1000000,"正確検定の総度数上限を超えました");
    int n=int(total),obs=int(rows[0][0]);
    int r=obs+int(rows[0][1]),c=obs+int(rows[1][0]);
    check(r>0 && r<n && c>0 && c<n,"周辺度数がゼロです");

    // 周辺和固定の超幾何分布。最頻値から両方向に隣接確率比をたどる。
    int low=max(0,r+c-n),high=min(r,c);
    int mode=int(int64_t(r+1)*(c+1)/(n+2));
    auto ratio=[&](int k) {
        return double(r-k)*(c-k)/(double(k+1)*(n-r-c+k+1));
    };
    double observed=1;
    for(int k=mode;k<obs;++k) observed*=ratio(k);
    for(int k=mode;k>obs;--k) observed/=ratio(k-1);
    Sum all,both,left,right;
    auto include=[&](int k,double weight) {
        all.add(weight);
        if(weight<=observed*(1+1e-10)) both.add(weight);
        if(k<=obs) left.add(weight);
        if(k>=obs) right.add(weight);
    };
    include(mode,1);
    double w=1;
    for(int k=mode;k<high;++k) include(k+1,w*=ratio(k));
    w=1;
    for(int k=mode;k>low;--k) include(k-1,w/=ratio(k-1));
    return arrayResult({both.get()/all.get(),left.get()/all.get(),right.get()/all.get()});
}

Value chiResult(double stat,double df) {
    return arrayResult({stat,df,bm::cdf(bm::complement(bm::chi_squared(df),stat))});
}
#include "regression.hpp"
#include "prediction.hpp"
Value goodness(int,Args a) {
    auto obs=sample(a[0],2),exp=sample(a[1],2);
    check(obs.size()==exp.size(),"カテゴリ数の不一致");
    Sum n,total,chi;
    for(size_t i=0;i<obs.size();++i) {
        check(exp[i]>0,"期待度数は正にしてください");
        n.add(countValue(obs[i]));
        total.add(exp[i]);
        double d=obs[i]-exp[i];
        chi.add(d*d/exp[i]);
    }
    check(n.get()>0 && abs(n.get()-total.get())<=1e-12*n.get(),"度数の合計が不正です");
    return chiResult(chi.get(),obs.size()-1);
}
Value independence(int,Args a) {
    auto rows=groups(a[0]);
    Vec cols(rows.front().size()),totals(rows.size());
    check(cols.size()>=2,"2列以上必要です");
    double n=0;
    for(size_t i=0;i<rows.size();++i) {
        check(rows[i].size()==cols.size(),"列数の不一致");
        for(size_t j=0;j<cols.size();++j) {
            double c=countValue(rows[i][j]);
            totals[i]+=c;
            cols[j]+=c;
            n+=c;
        }
    }
    check(n>0 && n<=9007199254740991.,"総度数が不正です");
    Sum chi;
    for(size_t i=0;i<rows.size();++i) {
        for(size_t j=0;j<cols.size();++j) {
            double e=totals[i]*cols[j]/n;
            check(e>0,"周辺度数がゼロです");
            double d=rows[i][j]-e;
            chi.add(d*d/e);
        }
    }
    return chiResult(chi.get(),(rows.size()-1.)*(cols.size()-1.));
}
Value anova(int,Args a) {
    auto rows=groups(a[0]);
    double base=rows.front().front(),n=0;
    Sum total,within,between;
    vector<Moments> stats;
    for(auto& row:rows) {
        for(double& v:row) v-=base;
        auto& m=stats.emplace_back(row);
        n+=m.n;
        total.add(m.mean()*m.n);
        within.add(m.ss);
    }
    for(auto& m:stats) {
        double d=m.mean()-total.get()/n;
        between.add(m.n*d*d);
    }
    double df1=rows.size()-1,df2=n-rows.size();
    check(df2>0 && within.get()>0,"群内分散が不足しています");
    double f=finiteResult((between.get()/df1)/(within.get()/df2));
    return arrayResult({f,df1,df2,bm::cdf(bm::complement(bm::fisher_f(df1,df2),f))});
}

template<int method> Value adjust(int,Args a) {
    auto p=sample(a[0]);
    for(double x:p) prob(x);
    auto ix=order(p);
    double bound=method==2?1:0;
    for(size_t i=0;i<p.size();++i) {
        size_t j=ix[method==2?p.size()-1-i:i];
        if constexpr(method==0) p[j]=min(1.,p[j]*p.size());
        if constexpr(method==1) p[j]=bound=min(1.,max(bound,p[j]*(p.size()-i)));
        if constexpr(method==2) p[j]=bound=min(bound,p[j]*p.size()/(p.size()-i));
    }
    return arrayResult(p);
}

// BCaの加速係数。平均は観測値の偏差に比例するため、全標本の再計算は不要。
// 中央値は1件抜いた後の中央の添字だけを元の整列済み列に写す。
template<bool med> double acceleration(Vec x) {
    size_t n=x.size();
    if constexpr(med) {
        sort(x.begin(),x.end());
        Vec jack(n);
        for(size_t i=0;i<n;++i){
            auto kept=[&](size_t j){return x[j+(j>=i)];};
            jack[i]=kept((n-2)/2)*.5+kept((n-1)/2)*.5;
        }
        x.swap(jack);
    }
    double center=average(x),scale=0;
    for(double& v:x) {
        v=finiteResult(med?center-v:v-center);
        scale=max(scale,abs(v));
    }
    if(scale==0) return 0;
    Sum square,cube;
    for(double v:x){
        double d=v/scale;
        square.add(d*d); cube.add(d*d*d);
    }
    return cube.get()/(6*pow(square.get(),1.5));
}
template<bool med,bool bca=false> Value bootstrap(int,Args a) {
    auto x=sample(a[0],bca?3:2);
    double alpha=tail(a[1]);
    int reps=integer(a[2],100,1000000);
    check(x.size()<=50000000u/reps,"再標本化の総数が上限を超えました");
    mt19937 rng(integer(a[3]));
    uniform_int_distribution<size_t> draw(0,x.size()-1);
    Vec estimates(reps),resampled(x.size());
    for(auto& b:estimates) {
        for(auto& v:resampled) v=x[draw(rng)];
        if constexpr(med) {
            sort(resampled.begin(),resampled.end());
            b=quant(resampled,.5);
        } else {
            b=average(resampled);
        }
    }
    sort(estimates.begin(),estimates.end());
    if constexpr(bca){
        if(estimates.front()==estimates.back()) return arrayResult({estimates.front(),estimates.back()});
        double observed;
        if constexpr(med){sort(x.begin(),x.end()); observed=quant(x,.5);}
        else observed=average(x);
        auto range=equal_range(estimates.begin(),estimates.end(),observed);
        double rank=(range.first-estimates.begin())+.5*(range.second-range.first);
        bm::normal norm;
        double bias=bm::quantile(norm,clamp(rank,.5,reps-.5)/reps);
        double acc=acceleration<med>(std::move(x));
        double z=bm::quantile(norm,alpha);
        auto adjusted=[&](double q){
            double v=bias+q,den=1-acc*v;
            check(den>0,"BCa補正が不安定です。標本や信頼水準を確認してください");
            return quant(estimates,bm::cdf(norm,bias+v/den));
        };
        return arrayResult({adjusted(z),adjusted(-z)});
    }
    return arrayResult({quant(estimates,alpha),quant(estimates,1-alpha)});
}
template<bool med> Value corrected(int n,Args a){return bootstrap<med,true>(n,a);}

struct BinarySample {
    Vec labels,scores;
    int positives=0;
    explicit BinarySample(Args a){
        int n=vectorLength(a[0]);
        check(n>0 && n<=1000000 && n==vectorLength(a[1]),"正解とスコアは同じ長さの1〜100万件です");
        labels=sample(a[0]); scores=sample(a[1]);
        for(double y:labels){
            check(y==0 || y==1,"正解は0または1です");
            positives+=int(y);
        }
    }
};
template<bool table> Value binaryRanking(int,Args a){
    BinarySample data(a);
    int n=int(data.labels.size()),pos=data.positives,neg=n-pos;
    check(pos && neg,"陽性と陰性の両方が必要です");
    vector<int> order(n);
    iota(order.begin(),order.end(),0);
    sort(order.begin(),order.end(),[&](int i,int j){return data.scores[i]>data.scores[j];});
    vector<Vec> rows;
    double tp=0,fp=0,area=0,ap=0;
    for(int i=0;i<n;){
        double threshold=data.scores[order[i]],oldTp=tp,oldFp=fp;
        // 同点群は一度に判定する。ROCは台形、APは再現率の増分による重み付き和。
        do {
            if(data.labels[order[i]]) ++tp; else ++fp;
        } while(++i<n && data.scores[order[i]]==threshold);
        double precision=tp/(tp+fp);
        area+=(fp-oldFp)*(tp+oldTp)/2;
        ap+=(tp-oldTp)*precision;
        if constexpr(table){
            check(rows.size()<100000,"しきい値は10万種類までです");
            rows.push_back({threshold,fp/neg,tp/pos,precision,2*tp/(pos+tp+fp),tp,fp,pos-tp,neg-fp});
        }
    }
    if constexpr(!table) return arrayResult({area/(double(pos)*neg),ap/pos});
    auto out=hajimu_array();
    for(auto& row:rows) hajimu_array_push(&out,arrayResult(row));
    return out;
}
Value calibration(int,Args a){
    BinarySample data(a);
    int k=integer(a[2],1,1000);
    Vec counts(k),pred(k),hits(k);
    double squared=0,error=0;
    for(size_t i=0;i<data.labels.size();++i){
        double p=prob(data.scores[i]),y=data.labels[i];
        int j=min(k-1,int(p*k));
        ++counts[j]; pred[j]+=p; hits[j]+=y;
        squared+=(p-y)*(p-y);
    }
    auto rows=hajimu_array();
    for(int i=0;i<k;++i) if(counts[i]){
        error+=abs(pred[i]-hits[i]);
        hajimu_array_push(&rows,arrayResult({double(i)/k,double(i+1)/k,counts[i],pred[i]/counts[i],hits[i]/counts[i]}));
    }
    auto out=arrayResult({squared/data.labels.size(),error/data.labels.size()});
    hajimu_array_push(&out,rows);
    return out;
}

enum Op {density,lower,upper,inverse};
template<Op op,class D> Value continuous(const D& d,double x) {
    if constexpr(op==inverse) return number(bm::quantile(d,prob(x,true)));
    if constexpr(op==density) return number(bm::pdf(d,x));
    if constexpr(op==lower) return number(bm::cdf(d,x));
    return number(bm::cdf(bm::complement(d,x)));
}
template<Op op> Value normalDist(int,Args a) {
    return continuous<op>(bm::normal(num(a[1]),num(a[2])),num(a[0]));
}
template<Op op> Value studentDist(int,Args a) {
    return continuous<op>(bm::students_t(num(a[1])),num(a[0]));
}
template<Op op> Value chiDist(int,Args a) {
    return continuous<op>(bm::chi_squared(num(a[1])),num(a[0]));
}
template<Op op> Value fisherDist(int,Args a) {
    return continuous<op>(bm::fisher_f(num(a[1]),num(a[2])),num(a[0]));
}
template<Op op,class D> Value discrete(const D& d,const Value& x,int maximum) {
    if constexpr(op==inverse) {
        double p=prob(num(x),true);
        // 最小の k: P(X<=k)>=p。Boost の既定の外向き丸めは使わない。
        auto reaches=[&](int k) {
            return p<=.5 ? bm::cdf(d,k)>=p : bm::cdf(bm::complement(d,k))<=1-p;
        };
        int lo=0,hi=min(1,maximum);
        while(hi<maximum && !reaches(hi)) hi=hi>maximum/2?maximum:hi*2;
        check(reaches(hi),"分位点が範囲外です");
        while(lo<hi) {
            int mid=lo+(hi-lo)/2;
            if(reaches(mid)) hi=mid;
            else lo=mid+1;
        }
        return number(lo);
    }
    int k=integer(x);
    if(k>maximum) return number(op==lower?1:0);
    return continuous<op>(d,k);
}
template<Op op> Value binomialDist(int,Args a) {
    int n=integer(a[1],1);
    return discrete<op>(bm::binomial(n,prob(num(a[2]))),a[0],n);
}
template<Op op> Value poissonDist(int,Args a) {
    return discrete<op>(bm::poisson(num(a[1])),a[0],INT32_MAX);
}
Value meanFn(int,Args a) { return number(average(sample(a[0]))); }
Value varianceFn(int,Args a) { Moments m(sample(a[0])); return number(m.var()); }
Value population_varianceFn(int,Args a) { Moments m(sample(a[0])); return number(m.ss/m.n); }
Value stddevFn(int,Args a) { Moments m(sample(a[0])); return number(sqrt(m.var())); }
Value population_stddevFn(int,Args a) { Moments m(sample(a[0])); return number(sqrt(m.ss/m.n)); }
Value standard_errorFn(int,Args a) { Moments m(sample(a[0])); return number(m.se()); }
Value rankFn(int,Args a) { return arrayResult(ranks(sample(a[0]))); }
}

PLUGIN("hajimu_stats",
    API("四分位範囲","iqr",iqr,1),
    API("中央絶対偏差","mad",mad,1),
    API("歪度","skewness",shape<3>,1),
    API("超過尖度","kurtosis",shape<4>,1),
    API("平均","mean",meanFn,1),
    API("不偏分散","variance",varianceFn,1),
    API("母分散","population_variance",population_varianceFn,1),
    API("標準偏差","stddev",stddevFn,1),
    API("母標準偏差","population_stddev",population_stddevFn,1),
    API("標準誤差","standard_error",standard_errorFn,1),
    API("要約統計","summary",summary,1),
    API("中央値","median",median,1),
    API("分位点","quantile",percentile,2),
    API("標準化","zscores",zscores,1),
    API("順位","ranks",rankFn,1),
    API("共分散","covariance",association<0>,2),
    API("ピアソン","pearson",association<1>,2),
    API("スピアマン","spearman",association<2>,2),
    API("相関検定","pearson_test",association<3>,2),
    API("単回帰","linear_regression",regression,2),
    API("回帰区間","regression_intervals",regressionCI,4),
    API("回帰診断","regression_diagnostics",regressionDiagnostics,2),
    API("順位和検定","mann_whitney",rankTest<true>,2),
    API("順位分散分析","kruskal_wallis",rankTest<false>,1),
    API("一標本検定","one_sample_t",oneSample,2),
    API("ウェルチ検定","welch_t",welch,2),
    API("対応あり検定","paired_t",paired,2),
    API("符号検定","sign_test",signTest,2),
    API("フィッシャー正確検定","fisher_exact",fisherExact,1),
    API("カイ二乗検定","chi_square",independence,1),
    API("適合度検定","chi_square_gof",goodness,2),
    API("一元配置分散分析","anova",anova,1),
    API("平均信頼区間","mean_ci",meanCI,2),
    API("計測要約","measurement_summary",measurementSummary,4),
    API("平均差信頼区間","welch_ci",welch,3),
    API("対応差信頼区間","paired_ci",pairedCI,3),
    API("比率信頼区間","wilson_ci",wilson,3),
    API("ボンフェローニ補正","bonferroni",adjust<0>,1),
    API("ホルム補正","holm",adjust<1>,1),
    API("多重検定補正","bh",adjust<2>,1),
    API("平均ブートストラップ","bootstrap_mean",bootstrap<false>,4),
    API("中央値ブートストラップ","bootstrap_median",bootstrap<true>,4),
    API("平均補正区間","bca_mean",corrected<false>,4),
    API("中央値補正区間","bca_median",corrected<true>,4),
    API("二値順位評価","binary_ranking",binaryRanking<false>,2),
    API("閾値評価表","threshold_curve",binaryRanking<true>,2),
    API("分類評価","classification_report",classificationReport,3),
    API("重み付分類評価","weighted_classification_report",classificationReport,4),
    API("多クラス確率評価","probability_scores",probabilityScores,4),
    API("回帰評価","regression_scores",regressionScores,2),
    API("重み付回帰評価","weighted_regression_scores",regressionScores,3),
    API("予測区間評価","interval_scores",intervalScores,4),
    API("確率校正評価","calibration",calibration,3),
    API("正規密度","normal_pdf",normalDist<density>,3),
    API("正規累積","normal_cdf",normalDist<lower>,3),
    API("正規上側","normal_sf",normalDist<upper>,3),
    API("正規分位点","normal_quantile",normalDist<inverse>,3),
    API("t密度","t_pdf",studentDist<density>,2),
    API("t累積","t_cdf",studentDist<lower>,2),
    API("t上側","t_sf",studentDist<upper>,2),
    API("t分位点","t_quantile",studentDist<inverse>,2),
    API("カイ二乗密度","chi_square_pdf",chiDist<density>,2),
    API("カイ二乗累積","chi_square_cdf",chiDist<lower>,2),
    API("カイ二乗上側","chi_square_sf",chiDist<upper>,2),
    API("カイ二乗分位点","chi_square_quantile",chiDist<inverse>,2),
    API("F密度","f_pdf",fisherDist<density>,3),
    API("F累積","f_cdf",fisherDist<lower>,3),
    API("F上側","f_sf",fisherDist<upper>,3),
    API("F分位点","f_quantile",fisherDist<inverse>,3),
    API("二項確率","binomial_pmf",binomialDist<density>,3),
    API("二項累積","binomial_cdf",binomialDist<lower>,3),
    API("二項上側","binomial_sf",binomialDist<upper>,3),
    API("二項分位点","binomial_quantile",binomialDist<inverse>,3),
    API("ポアソン確率","poisson_pmf",poissonDist<density>,2),
    API("ポアソン累積","poisson_cdf",poissonDist<lower>,2),
    API("ポアソン上側","poisson_sf",poissonDist<upper>,2),
    API("ポアソン分位点","poisson_quantile",poissonDist<inverse>,2))
