#pragma once
#include <cassert>
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <map>
#include <unordered_map>
#include <array>
#include <vector>
#include <string>
using namespace std;
using V=uint64_t;
using U=__uint128_t;
struct Row {
 V x[7];
 unsigned short mod[15];
 unsigned char w,u,wt[7],batch,past[6];
 U n;
};
const V ALT=0x555555555ULL;
inline int misses(V x){return __builtin_popcountll((x|(x>>1))&ALT);}
vector<Row> load(string samples,bool heavy){
 vector<Row> a;
 for(char s:samples){
  ifstream in("build/"+string(1,s)+".txt");assert(in);
  int b,w,u;V hi,lo;
  while(in>>b>>hi>>lo>>w>>u){
    Row r{};r.n=(U(hi)<<64)+lo;r.batch=b;r.w=w;r.u=u;
    int sum=0;
    for(int j=0;j<7;j++){in>>r.x[j];sum+=(r.wt[j]=__builtin_popcountll(r.x[j]));}
    assert(sum==u);
    for(auto& e:r.mod)in>>e;
    for(auto& e:r.past){int z;in>>z;e=z;}
    assert(in);
    if(!heavy||u>=142)a.push_back(r);
  }
 }
 return a;
}
struct Ledger{
 V counts[7][109][19]={};
 void add(int i,int f,int d){++counts[i][f][d];}
 void pair(const int* f,const int* d){for(int j=0;j<7;j++)add(j,f[j],d[j]);}
 void write(ostream& out,string label){
  for(int i=0;i<7;i++) for(int f=0;f<=18*i;f++) for(int d=0;d<=18;d++)
   if(auto n=counts[i][f][d])out<<label<<" "<<i+1<<" "<<f<<" "<<d<<" "<<n<<"\n";
 }
};
