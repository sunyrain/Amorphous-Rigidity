// Cardinality witnesses for degree-constrained packing of short contacts.
// The separate verifier only needs a packing and a deletion set.
#include <algorithm>
#include <cassert>
#include <iostream>
#include <numeric>
#include <vector>
using std::vector;

struct Search {
    int n;
    vector<vector<int>> edges;
    vector<int> mate, parent, base, queue, seen;
    vector<char> outer, shrinking, D;
    int step = 0;
    explicit Search(int m):n(m),edges(n),mate(n,-1),parent(n),base(n),
                           seen(n),outer(n),shrinking(n),D(n) {}
    void connect(int i,int j) { edges[i].push_back(j);edges[j].push_back(i); }
    void pair(int a,int b) { mate[a]=b;mate[b]=a; }
    int root(int a,int b) {
        ++step;
        for(;;) {
            a=base[a]; seen[a]=step;
            if (mate[a]<0) break;
            a=parent[mate[a]]; assert(a>=0);
        }
        for(;;) {
            b=base[b]; if(seen[b]==step) return b;
            assert(mate[b]>=0); b=parent[mate[b]]; assert(b>=0);
        }
    }
    void reroute(int a,int r,int from) {
        while(base[a]!=r) {
            int b=mate[a]; assert(b>=0);
            shrinking[base[a]]=shrinking[base[b]]=true;
            parent[a]=from; from=b;
            a=parent[b]; assert(a>=0);
        }
    }
    void enqueue(int i) {
        if(!outer[i]) { outer[i]=true; queue.push_back(i); }
    }
    bool augment(int v0) {
        std::iota(base.begin(),base.end(),0);
        std::fill(outer.begin(),outer.end(),false);
        std::fill(parent.begin(),parent.end(),-1);
        queue.clear();enqueue(v0);
        for(int head=0;head<(int)queue.size();++head) {
            int a=queue[head];
            for(int b:edges[a]) {
                if(base[a]==base[b]||mate[a]==b) continue;
                if(outer[b]) {
                    int r=root(a,b);
                    std::fill(shrinking.begin(),shrinking.end(),false);
                    reroute(a,r,b);reroute(b,r,a);
                    for(int i=0;i<n;i++) if(shrinking[base[i]]) {
                        base[i]=r;enqueue(i);
                    }
                } else if(parent[b]<0) {
                    parent[b]=a;
                    if(mate[b]<0) {
                        while(b>=0) {
                            int prev=parent[b], next=mate[prev];
                            pair(prev,b);b=next;
                        }
                        return true;
                    }
                    enqueue(mate[b]);
                }
            }
        }
        for(int i:queue) D[i]=true;
        return false;
    }
    vector<int> solve() {
        for(;;) {
            std::fill(D.begin(),D.end(),false);
            bool changed=false;
            for(int i=0;i<n;i++) if(mate[i]<0 && augment(i)) changed=true;
            if(!changed) break;
        }
        vector<int> S;
        for(int i=0;i<n;i++)
            if(!D[i] && std::any_of(edges[i].begin(),edges[i].end(),
                                    [&](int j){return D[j];})) S.push_back(i);
        return S;
    }
};

int main() {
    int n,m;
    while(std::cin>>n>>m) {
        vector<int> first(n+1), next(n);
        for(int i=0;i<n;i++) {
            int b; std::cin>>b; first[i+1]=first[i]+b;next[i]=first[i];
        }
        int T=first[n];
        Search search(T+2*m);
        for(int i=0;i<m;i++) {
            int x,y;std::cin>>x>>y;
            int u=T+2*i,v=u+1;
            search.connect(u,v);
            for(int j=first[x];j<first[x+1];j++) search.connect(u,j);
            for(int j=first[y];j<first[y+1];j++) search.connect(v,j);
            if(next[x]<first[x+1] && next[y]<first[y+1]) {
                search.pair(u,next[x]++);search.pair(v,next[y]++);
            } else search.pair(u,v);
        }
        auto S=search.solve();
        for(int i=0;i<m;i++) {
            int k=T+2*i;
            if(search.mate[k]>=0 && search.mate[k]<T &&
               search.mate[k+1]>=0 && search.mate[k+1]<T) std::cout<<i<<' ';
        }
        std::cout<<'\n';
        for(int j:S) std::cout<<j<<' ';
        std::cout<<'\n'<<std::flush;
    }
}
