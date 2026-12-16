// Bounded arithmetic trace for a native-vs-GMP comparison.
// This visits at most 12 vertex tuples in each of eight fixed cells.
// It is an arithmetic cross-check, not a replacement for a full certificate.
#define main supplied_verifier_entry
#include "verify_fine_independent.cpp"
#undef main
#include <string>

std::string decimal(const Big& value) {
#ifdef USE_GMP
    return value.get_str();
#else
    if(value==0) return "0";
    Big x=value;bool negative=x<0;if(negative)x=-x;
    std::string s;
    while(x){s.push_back(char('0'+x%10));x/=10;}
    if(negative)s.push_back('-');std::reverse(s.begin(),s.end());return s;
#endif
}

template<class A> void array_json(const A& a) {
    std::cout<<'[';
    for(std::size_t i=0;i<a.size();++i){if(i)std::cout<<',';std::cout<<a[i];}
    std::cout<<']';
}

int main() {
    set_constants();
    const int codes[]={0,91,364,728};
    const std::array<std::array<int,4>,2> choices={
        std::array<int,4>{1,0,3,2},std::array<int,4>{1,2,3,0}};
    std::uint64_t records=0;
    for(int code:codes) for(const auto& choice:choices) {
        Cell cell;cell.least=choice;cell.generation=16;
        Small common=depth_sum/4,extra=depth_sum%4;
        for(int i=0;i<4;++i){Small center=common+(i<extra);cell.depth[i]={center-scale/64,center+scale/64};}
        if(!contract(cell))throw std::logic_error("Unexpected empty trace cell");
        const auto caps=excursion_caps(code);
        std::array<std::vector<Row>,4> vertices;
        bool empty=false;
        for(int i=0;i<4;++i){vertices[i]=polygon_vertices(cell,i,caps[i]);empty|=vertices[i].empty();}
        if(empty)continue;
        std::vector<std::pair<int,int>> pairs;
        for(int i=0;i<4;++i)for(int j=i+1;j<4;++j)
            if(choice[i]==j&&choice[j]==i)pairs.emplace_back(i,j);
        const Big cube=Big(vertex_scale)*vertex_scale*vertex_scale;
        auto cyc=[](const Row&a,const Row&b,const Row&c,int i,int j,int k)->Big{
            return Big(a[j])*b[k]*c[i]+Big(a[k])*b[i]*c[j];};
        unsigned tuples=0;
        for(const Row&a:vertices[0])for(const Row&b:vertices[1])
        for(const Row&c:vertices[2])for(const Row&d:vertices[3]) {
            if(tuples++>=12)goto next_cell;
            const std::array<Row,4> rows{a,b,c,d};
            const std::array<Big,4> residuals={
                td*cyc(b,c,d,1,2,3)-tn*cube,
                td*cyc(a,c,d,0,2,3)-tn*cube,
                td*cyc(a,b,d,0,1,3)-tn*cube,
                td*cyc(a,b,c,0,1,2)-tn*cube};
            Row linear{};Big products=0;
            for(auto[i,j]:pairs){linear[i]+=rows[i][j];linear[j]+=rows[j][i];products+=Big(rows[i][j])*rows[j][i];}
            Big offset=-Big(volume_scale)*scale*vertex_scale*products
                -(Big(volume_n)*scale-volume_scale*(scale+depth_sum))*cube;
            for(int candidate=0;candidate<3;++candidate) {
                const Small mu=candidate==0?0:16;
                std::array<int,4> weight=candidate==2?std::array<int,4>{3,2,2,2}:std::array<int,4>{1,1,1,1};
                Big constant=mu*td*offset;
                std::array<Big,4> coefficients;
                for(int i=0;i<4;++i){
                    Big corner=volume_scale*weight[i]*residuals[i];
                    constant+=depth_sum*corner;
                    coefficients[i]=-corner+Big(mu)*td*volume_scale*linear[i]*vertex_scale*vertex_scale;
                }
                bool pass=affine_nonnegative(cell,constant,coefficients);
                std::cout<<"{\"code\":"<<code<<",\"Q\":"<<scale<<",\"S\":"<<vertex_scale
                         <<",\"DQ\":"<<depth_sum<<",\"lo\":[";
                for(int i=0;i<4;++i){if(i)std::cout<<',';std::cout<<cell.depth[i].low;}
                std::cout<<"],\"hi\":[";
                for(int i=0;i<4;++i){if(i)std::cout<<',';std::cout<<cell.depth[i].high;}
                std::cout<<"],\"least\":";array_json(choice);
                std::cout<<",\"rows\":[";for(int i=0;i<4;++i){if(i)std::cout<<',';array_json(rows[i]);}
                std::cout<<"],\"weight\":";array_json(weight);
                std::cout<<",\"mu\":"<<mu<<",\"constant\":\""<<decimal(constant)<<"\",\"coefficients\":[";
                for(int i=0;i<4;++i){if(i)std::cout<<',';std::cout<<'\"'<<decimal(coefficients[i])<<'\"';}
                std::cout<<"],\"pass\":"<<(pass?"true":"false")<<"}\n";++records;
            }
        }
        next_cell:;
    }
    if(records<100)throw std::logic_error("Unexpectedly short arithmetic sample");
    return 0;
}
