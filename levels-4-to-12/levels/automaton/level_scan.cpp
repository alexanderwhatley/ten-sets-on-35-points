// Enumerate level k and k+1 edges by sorting slopes separately at each origin.
// Every comparison is an integer determinant. Equal slopes at a common origin
// are grouped and cannot contribute a strict edge.
#include <algorithm>
#include <cstdint>
#include <numeric>
#include <set>
#include <vector>
#include <gmpxx.h>
#include <type_traits>
using namespace std;using cpp_int=mpz_class;
template<class T>T castnum(const cpp_int& n){if constexpr(is_same_v<T,cpp_int>){return n;}else{string s=n.get_str();T t=0;for(char c:s)if(c!='-')t=t*10+c-'0';return s[0]=='-'?-t:t;}}
template<class T> int sweep(int n,int k,const vector<cpp_int>& x,const vector<cpp_int>& y,int*out){
 vector<T> X(n),Y(n),d(n),s(n);for(int i=0;i<n;i++){X[i]=castnum<T>(x[i]);Y[i]=castnum<T>(y[i]);}int *cur=out;
 for(int i=0;i<n;i++){
  vector<int> order;set<int> earlier,later;for(int j=0;j<n;j++)if(i!=j){order.push_back(j);if(j<i)earlier.insert(j);d[j]=(i<j)?X[j]-X[i]:X[i]-X[j];s[j]=(i<j)?Y[j]-Y[i]:Y[i]-Y[j];}
  auto cmp=[&](int a,int b){return s[a]*d[b]<s[b]*d[a];};sort(order.begin(),order.end(),cmp);
  for(size_t at=0;at<order.size();){size_t end=at+1;while(end<order.size()&&!cmp(order[at],order[end]))end++;
   for(size_t h=at;h<end;h++)if(order[h]<i)earlier.erase(order[h]);int cnt=earlier.size()+later.size();int j=order[at];
   if(end==at+1&&j>i&&(cnt==k-1||cnt==k)){*cur++=i;*cur++=j;*cur++=cnt;for(int a:earlier)*cur++=a;for(int a:later)*cur++=a;}
   for(size_t h=at;h<end;h++)if(order[h]>i)later.insert(order[h]);at=end;
  }
 }return cur-out;
}
extern "C" int scan_levels(int n,int k,const char** xval,const char** bval,int*out){
 vector<cpp_int>x(n),y(n);for(int i=0;i<n;i++){x[i]=cpp_int(xval[i]);y[i]=x[i]*x[i]+cpp_int(bval[i]);}auto mm=minmax_element(y.begin(),y.end());cpp_int range=*mm.second-*mm.first;cpp_int shift=y[0];for(auto&v:y)v-=shift;cpp_int bound=2*(x.back()-x.front())*range;int bits=mpz_sizeinbase(bound.get_mpz_t(),2);
 if(bits<124)return sweep<__int128>(n,k,x,y,out);
 return sweep<cpp_int>(n,k,x,y,out);
}
