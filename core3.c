/* Connected graphs with s vertices and s+2 edges, plus other tree components of given sizes, 2r+3 vertices in all.
   2-core = subdivided kernel; each 2-core vertex u carries weight w(u)=1+hanging trees. After deleting u the hanging part
   gives only the guaranteed subset sums 0 and w(u)-1. Reports weighted cores for which no set of <=3 core vertices wins. */
int printf(const char*,...);int atoi(const char*);void*memset(void*,int,__SIZE_TYPE__);
/* the 15 connected multigraphs with min degree >= 3 and cyclomatic number 3 (see kernels.py): vertices, edges, edge list */
static const int nk=15,kb[]={1,2,2,2,2,3,3,3,3,3,4,4,4,4,4},ke[]={3,4,4,4,4,5,5,5,5,5,6,6,6,6,6},ks[][12]={{0,0,0,0,0,0},
 {0,0,0,0,0,1,1,1},
 {0,0,0,1,0,1,0,1},
 {0,0,0,1,0,1,1,1},
 {0,1,0,1,0,1,0,1},
 {0,0,0,1,0,1,1,2,2,2},
 {0,0,0,1,0,2,1,1,2,2},
 {0,0,0,1,0,2,1,2,1,2},
 {0,0,0,1,1,2,1,2,1,2},
 {0,1,0,1,0,2,0,2,1,2},
 {0,0,0,1,1,2,1,2,2,3,3,3},
 {0,0,0,1,1,2,1,3,2,2,3,3},
 {0,0,0,1,1,2,1,3,2,3,2,3},
 {0,1,0,1,0,2,1,3,2,3,2,3},
 {0,1,0,2,0,3,1,2,1,3,2,3}};
int r,s,oth[20],no;unsigned long long tot,bad;unsigned S0;
int n,adj[20],w[20],b0;int len[8];
static int comps(int left,unsigned S){while(left){int c=left&-left,f=c;while(f){int v=__builtin_ctz(f);f&=f-1;int q=adj[v]&left&~c;c|=q;f|=q;}left&=~c;int z=0;for(int m=c;m;m&=m-1)z+=w[__builtin_ctz(m)];S|=S<<z;}return S;}
static int win(){int all=(1<<n)-1;
 for(int a=0;a<n;a++){unsigned Sa=S0|S0<<(w[a]-1);unsigned W=((1u<<(r+3))-(1u<<r));if(comps(all&~(1<<a),Sa)&W)return 1;
  for(int b=a+1;b<n;b++){unsigned Sb=Sa|Sa<<(w[b]-1);W=3u<<r;if(comps(all&~(1<<a|1<<b),Sb)&W)return 1;
   for(int c=b+1;c<n;c++){unsigned Sc=Sb|Sb<<(w[c]-1);if(comps(all&~(1<<a|1<<b|1<<c),Sc)>>r&1)return 1;}}}
 return 0;}
static void wt(int i,int left){if(i==n-1){w[i]=left;tot++;if(!win()){bad++;if(bad<=12){printf("  bad n=%d w:",n);for(int j=0;j<n;j++)printf(" %d",w[j]);printf(" | len");for(int j=0;j<6;j++)printf(" %d",len[j]);printf("\n");}}return;}
 for(int x=1;left-x>=n-1-i;x++){w[i]=x;wt(i+1,left-x);}}
static void go(int k){int b=kb[k];n=b;memset(adj,0,sizeof adj);for(int i=0;i<ke[k];i++){int x=ks[k][2*i],y=ks[k][2*i+1],p=x;for(int j=0;j<len[i];j++){adj[p]|=1<<n;adj[n]|=1<<p;p=n++;}adj[p]|=1<<y;adj[y]|=1<<p;}wt(0,s);}
static void ln(int k,int i,int left){if(i==ke[k]){for(int j=i;j<8;j++)len[j]=0;go(k);return;}int x=ks[k][2*i],y=ks[k][2*i+1];int lo=x==y?2:0;
 int same=i&&ks[k][2*i-2]==x&&ks[k][2*i-1]==y;if(same){lo=len[i-1];if(lo<1)lo=1;} /* parallel edges: sorted, at most one empty */
 for(int l=lo;l<=left;l++){len[i]=l;ln(k,i+1,left-l);}}
int main(int c,char**v){
 r=atoi(v[1]);s=atoi(v[2]);S0=1;for(int i=3;i<c;i++)S0|=S0<<atoi(v[i]);
 for(int k=0;k<nk;k++)if(kb[k]<=s)ln(k,0,s-kb[k]);
 printf("r=%d C=%d others",r,s);for(int i=3;i<c;i++)printf(" %s",v[i]);printf(": weighted cores %llu, bad %llu\n",tot,bad);return 0;}
