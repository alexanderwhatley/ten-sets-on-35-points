// Shared finite-boundary maximization over bit-mask intersections.
struct Item {uint64_t mask;int value;};
struct Node {uint64_t common,united;int lo,hi;int lower=-1,upper=-1;uint16_t value=0;};
struct MaskTree {
 vector<Item>items;vector<Node>nodes;
 explicit MaskTree(vector<Item>&&data):items(move(data)){nodes.reserve(items.size()/3);build(0,items.size());}
 int build(int lo,int hi){
  int id=nodes.size();uint64_t all=~0ULL,united=0;int val=0;for(int i=lo;i<hi;i++){all&=items[i].mask;united|=items[i].mask;val=max(val,items[i].value);}
  nodes.push_back({all,united,lo,hi,-1,-1,uint16_t(val)});if(hi-lo<=18){sort(items.begin()+lo,items.begin()+hi,[](auto a,auto b){return a.value>b.value;});return id;}
  uint64_t varying=all^united;assert(varying);int stride=max(1,(hi-lo)/64);int samples=(hi-lo+stride-1)/stride;int best=0;uint64_t pick=0;
  for(uint64_t v=varying;v;v&=v-1){uint64_t bit=v&-v;int count=0;for(int u=lo;u<hi;u+=stride)count+=(items[u].mask&bit)!=0;int gain=min(count,samples-count);if(gain>best||!pick)best=gain,pick=bit;}
  auto mid=partition(items.begin()+lo,items.begin()+hi,[&](auto a){return !(a.mask&pick);})-items.begin();assert(mid>lo&&mid<hi);int l=build(lo,mid),h=build(mid,hi);if(nodes[l].value<nodes[h].value)swap(l,h);nodes[id].lower=l;nodes[id].upper=h;return id;
 }
 int best(uint64_t query,int u=0,int incumbent=-1)const{
  auto&n=nodes[u];if(n.value<=incumbent||(n.common&query))return incumbent;if(!(n.united&query))return n.value;
  if(n.lower<0){for(int i=n.lo;i<n.hi&&items[i].value>incumbent;i++)if(!(items[i].mask&query))return items[i].value;return incumbent;}
  incumbent=best(query,n.lower,incumbent);return best(query,n.upper,incumbent);
 }
};
template<class K>uint64_t project(int k,K state){uint64_t result=0;for(int j=1;j<k;j++)result|=uint64_t((state>>(T(j)+1))&((K(1)<<j)-1))<<T(j-1);return result;}
uint64_t reverse_core(int k,uint64_t m){uint64_t a=0;for(int j=1;j<k;j++)for(int i=1;i<=j;i++)if(m>> (T(j-1)+i-1)&1)a|=1ULL<<(T(k-i-1)+k-j-1);return a;}
template<class K> unordered_map<uint64_t,int> initial(int k){
 unordered_map<K,int,Hash<K>>prev{{0,0}},next;unordered_map<uint64_t,int>answer;
 for(int h=0;h<k;h++){
  next.clear();for(auto&[s,value]:prev)transitions(h,s,1,0,[&](K state,uint16_t end,uint16_t){int score=value+popcount(end);if(h==k-1){int&slot=answer[project(k,state)];slot=max(slot,score);}else{int&slot=next[state];slot=max(slot,score);}});prev.swap(next);
 }return answer;
}
