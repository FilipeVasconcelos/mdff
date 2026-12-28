# TRAJFF -> TRAJFF with the species drawn at random among the same positions
# (control : same packing, no chemical/charge order)
BEGIN { sd=1+7919*seed; for(i=0;i<10;i++) rnd() ; n=0 }
$1!="A" && $1!="B" || NF<4 { if(n) out(); print; next }
{ lab[n]=$1; sub(/^ *[AB] +/,""); pos[n++]=$0 }
END { out() }
function out(  i,j,t) {
  for(i=n-1;i>0;i--){ j=int(rnd()*(i+1)); t=pos[i]; pos[i]=pos[j]; pos[j]=t }
  for(i=0;i<n;i++) print lab[i], pos[i]; n=0 }
function rnd() { sd=(sd*16807)%2147483647; return sd/2147483647 }     # own generator : srand is ignored by some versions of mawk
