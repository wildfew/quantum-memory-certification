// Independent implementation of the perturb-and-pool procedure in arXiv:2401.12434.
// The detector record is the only shot-level input. Labels are read by the separate scorer.
#include "pymatching/sparse_blossom/driver/mwpm_decoding.h"
#include "pymatching/sparse_blossom/driver/user_graph.h"
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <optional>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

using Clock = std::chrono::steady_clock;
using Nodes = std::vector<uint64_t>;
long long elapsed(Clock::time_point start) {
    return std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() - start).count();
}
void check(bool ok, const char *msg) {
    if (!ok) throw std::runtime_error(msg);
}
struct Edge {
    int u, v, logical;
    double probability;
    uint64_t original;
};
struct Joint {size_t a, b; double probability;};

uint64_t key(int a, int b) {
    if (b >= 0 && a > b) std::swap(a,b);
    return (uint64_t(uint32_t(a)) << 32) | uint32_t(b);
}
struct Spec {
    int width;
    std::vector<Edge> edges;
    std::vector<Joint> pairs;
    std::vector<double> incident;
    std::unordered_map<uint64_t, size_t> edge_index;

    explicit Spec(const std::string &path) {
        std::ifstream in(path);
        size_t n, m;
        check(bool(in >> width >> n >> m), "invalid model header");
        edges.resize(n);
        for (size_t i=0; i<n; ++i) {
            auto &e=edges[i];
            check(bool(in >> e.u >> e.v >> e.logical >> e.probability >> e.original), "invalid edge");
            check(e.u >= 0 && e.u < width && (e.v==-1 || (e.u<e.v && e.v<width)) &&
                  (e.logical==0 || e.logical==1) && e.probability>0 && e.probability<0.5,
                  "edge outside model");
            check(edge_index.emplace(key(e.u, e.v), i).second, "duplicate edge");
            incident.push_back(e.probability);
        }
        pairs.resize(m);
        for (auto &j : pairs) {
            check(bool(in >> j.a >> j.b >> j.probability), "invalid pair");
            check(j.a<n && j.b<n && j.a!=j.b && j.probability>0 && j.probability<0.5, "invalid pair rate");
            incident[j.a] += j.probability;
            incident[j.b] += j.probability;
        }
    }
};
// Stateless SplitMix64. A retained edge uses the same draw in both arms of a member.
uint64_t mix(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x>>30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x>>27)) * 0x94d049bb133111ebULL;
    return x ^ (x>>31);
}
double perturb(unsigned member, unsigned phase, uint64_t id, double alpha) {
    uint64_t bits = mix(20261208ULL ^ mix(member) ^ mix(phase+128) ^ mix(id+256));
    double uniform = (double(bits>>12)+0.5) / 4503599627370496.0;
    return 1.0 + alpha*(2.0*uniform-1.0);
}
void add(pm::UserGraph &g, const Edge &e, double cost) {
    std::vector<size_t> obs;
    if (e.logical) obs.push_back(0);
    if (e.v<0) g.add_or_merge_boundary_edge(e.u,obs,cost,0);
    else g.add_or_merge_edge(e.u,e.v,obs,cost,0);
}
double prior_cost(double p) {return std::log((1.0-p)/p);}

pm::Mwpm member_graph(const Spec &s, unsigned member, bool first) {
    pm::UserGraph graph(s.width,1);
    std::vector<pm::UserEdge*> user_edges;
    for (const auto &e : s.edges) {
        double p = e.probability * perturb(member, first ? 1 : 2, e.original, first ? 1.0 : 0.8);
        add(graph,e,-std::log(p));
        user_edges.push_back(&graph.edges.back());
    }
    if (!first) {
        auto imply = [&](size_t a, size_t b, double joint) {
            auto &target=s.edges[b];
            uint64_t directed=(s.edges[a].original<<32) | target.original;
            double p=(joint/s.incident[a])*perturb(member,3,directed,0.5);
            check(p>0 && p<=1,"invalid perturbed conditional probability");
            user_edges[a]->implied_weights_for_other_edges.push_back(
                {size_t(target.u),size_t(target.v),-std::log(p)});
        };
        for (const auto &j : s.pairs) {
            imply(j.a,j.b,j.probability);
            imply(j.b,j.a,j.probability);
        }
    }
    return graph.to_mwpm(pm::NUM_DISTINCT_WEIGHTS,true);
}
pm::Mwpm likelihood_graph(const Spec &s) {
    pm::UserGraph graph(s.edges.size(),0);
    for (size_t i=0;i<s.edges.size();++i)
        graph.add_or_merge_boundary_edge(i,{},prior_cost(s.edges[i].probability),0);
    for (const auto &j : s.pairs)
        graph.add_or_merge_edge(j.a,j.b,{},prior_cost(j.probability),0);
    return graph.to_mwpm(pm::NUM_DISTINCT_WEIGHTS,false);
}
struct Output {
    unsigned votes=0;
    double lowest=std::numeric_limits<double>::infinity();
    unsigned logical=0;
};
struct Arm {
    Spec s;
    std::optional<pm::Mwpm> likelihood;
    std::vector<double> projected_cost;
    std::vector<Nodes> events;
    std::vector<Output> pool;
    long long extraction=0, finalization=0;
    std::vector<long long> duration;
    explicit Arm(const std::string &file) : s(file) {
        if (!s.pairs.empty()) likelihood.emplace(likelihood_graph(s));
        for (const auto &e:s.edges) projected_cost.push_back(prior_cost(e.probability));
    }
    void extract(const std::vector<uint8_t> &raw, size_t n, int source_width,
                 const std::vector<int> &columns) {
        auto start=Clock::now();
        check(int(columns.size())==s.width,"column count differs from model width");
        events.resize(n);
        size_t stride=(source_width+7)/8;
        // Prepare each retained detector list from the same recorded bytes, once per ensemble.
        for(size_t r=0;r<n;++r)
            for(size_t i=0;i<columns.size();++i) {
                int c=columns[i];
                if (raw[r*stride+c/8] & (1u<<(c%8))) events[r].push_back(i);
            }
        pool.resize(n);
        extraction=elapsed(start);
    }
    void run(unsigned member) {
        std::optional<pm::Mwpm> first;
        if (!s.pairs.empty()) first.emplace(member_graph(s,member,true));
        auto last=member_graph(s,member,false);
        std::vector<int64_t> first_edges, chosen;
        Nodes edge_ids;
        auto predict = [&](size_t r, bool validate) {
            if(first) {
                first_edges.clear();
                pm::decode_detection_events_to_edges(*first,events[r],first_edges);
                last.flooder.graph.reweight_for_edges(first_edges);
                last.search_flooder.graph.reweight_for_edges(first_edges);
            }
            chosen.clear();
            pm::decode_detection_events_to_edges(last,events[r],chosen);
            if(first) {
                last.flooder.graph.undo_reweights();
                last.search_flooder.graph.undo_reweights();
            }
            edge_ids.clear();
            unsigned logical=0;
            double cost=0;
            for(size_t i=0;i<chosen.size();i+=2) {
                size_t e=s.edge_index.at(key(chosen[i],chosen[i+1]));
                logical ^= s.edges[e].logical;
                if(likelihood) edge_ids.push_back(e);
                else cost+=projected_cost[e];
            }
            if(likelihood)
                cost=double(pm::decode_detection_events_for_up_to_64_observables(*likelihood,edge_ids,false).weight);
            if(validate) {
                std::vector<uint8_t> syndrome(s.width);
                for(auto v:events[r]) syndrome[v]^=1;
                for(auto v:chosen) if(v>=0) syndrome[v]^=1;
                check(std::none_of(syndrome.begin(),syndrome.end(),[](auto v){return v!=0;}),
                      "candidate correction fails the input syndrome");
            }
            return std::pair<unsigned,double>{logical,cost};
        };
        for(size_t r=0;r<std::min<size_t>(64,events.size());++r) predict(r,true);
        auto start=Clock::now();
        for(size_t r=0;r<events.size();++r) {
            auto [logical,cost]=predict(r,false);
            auto &out=pool[r];
            out.votes+=logical;
            if(cost<out.lowest) {
                out.lowest=cost;
                out.logical=logical;
            }
        }
        duration.push_back(elapsed(start));
    }
    void save(const std::string &prefix,int members) {
        auto start=Clock::now();
        std::vector<uint8_t> bits;
        for (const auto &v:pool) {
            bits.push_back(v.logical);
            bits.push_back(2*v.votes>unsigned(members));
            bits.push_back(v.votes);
        }
        finalization=elapsed(start);
        std::ofstream out(prefix+".b8",std::ios::binary);
        out.write(reinterpret_cast<const char*>(bits.data()),bits.size());
        check(bool(out),"could not write predictions");
        std::ofstream t(prefix+".ns");
        t<<extraction<<" "<<finalization<<"\n";
        for(auto x:duration) t<<x<<"\n";
        check(bool(t),"could not write durations");
    }
};
// Each input row in the manifest supplies the model, its visible detector columns, and an output prefix.
// The same record can therefore be decoded with any one arm or with an interleaved timing panel.
struct Job {
    std::unique_ptr<Arm> arm;
    std::string prefix;
};

int main(int argc, char **argv) {
    try {
        check(argc==7, "Usage: ensemble raw.b8 source-width panel.txt members rotation direction");
        int width=std::stoi(argv[2]), members=std::stoi(argv[4]);
        unsigned rotation=std::stoul(argv[5]);
        bool reverse=std::stoi(argv[6])!=0;
        check(width>0 && members>0 && members<=255 && members%2==1, "invalid width or member count");
        std::ifstream input(argv[1],std::ios::binary | std::ios::ate);
        check(bool(input),"missing packed input");
        size_t bytes=size_t(input.tellg()), stride=(width+7)/8;
        check(bytes>0 && bytes%stride==0,"wrong shot width");
        std::vector<uint8_t> raw(bytes);
        input.seekg(0);
        check(bool(input.read(reinterpret_cast<char*>(raw.data()),bytes)),"incomplete shots");
        std::ifstream panel(argv[3]);
        std::vector<Job> jobs;
        std::string model,columns,prefix;
        while (std::getline(panel,model)) {
            check(bool(std::getline(panel,columns)) && bool(std::getline(panel,prefix)), "incomplete panel");
            std::ifstream cols(columns);
            std::vector<int> visible;
            for (int v; cols>>v;) {
                check(v>=0 && v<width && (visible.empty() || v>visible.back()),"invalid column");
                visible.push_back(v);
            }
            auto arm=std::make_unique<Arm>(model);
            arm->extract(raw,bytes/stride,width,visible);
            jobs.push_back({std::move(arm),prefix});
        }
        check(!jobs.empty(),"empty panel");
        const int count=int(jobs.size());
        for (int j=0;j<members;++j) {
            const int first=int((rotation+unsigned(j))%unsigned(count));
            const int step=((j%2!=0) ^ reverse) ? -1 : 1;
            for(int position=0;position<count;++position) {
                auto &job=jobs[(first+step*position+count)%count];
                job.arm->run(j);
            }
        }
        for (auto &job:jobs) job.arm->save(job.prefix,members);
    } catch (const std::exception &e) {std::cerr<<e.what()<<"\n";return 1;}
}
