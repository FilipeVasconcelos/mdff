# TRAJFF -> TRAJFF with the species drawn at random among the same positions
# (control : same packing, no chemical/charge order)
BEGIN { srand(seed) ; n=0 }
$1!="A" && $1!="B" || NF<4 { if(n) out(); print; next }
{ lab[n]=$1; sub(/^ *[AB] +/,""); pos[n++]=$0 }
END { out() }
function out(  i,j,t) {
  for(i=n-1;i>0;i--){ j=int(rand()*(i+1)); t=pos[i]; pos[i]=pos[j]; pos[j]=t }
  for(i=0;i<n;i++) print lab[i], pos[i]; n=0 }
