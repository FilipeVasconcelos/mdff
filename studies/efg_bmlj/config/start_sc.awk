# simple cubic start : N ions (default 1000), nA of them A, at random sites, density rho
BEGIN { sd=1+7919*seed; for(i=0;i<10;i++) rnd(); if(!N) N=1000; n=1; while(n*n*n<N) n++; M=n*n*n; a=(N/rho)^(1/3)
  for(i=0;i<M;i++) p[i]=i
  for(i=M-1;i>0;i--){ j=int(rnd()*(i+1)); t=p[i]; p[i]=p[j]; p[j]=t }
  print N; print "BMLJ"
  printf "%.12f 0.0 0.0\n0.0 %.12f 0.0\n0.0 0.0 %.12f\n",a,a,a
  print 2; print "A B"; print nA,N-nA; print "Direct"
  for(k=0;k<N;k++){ i=p[k]; printf "%s %.10f %.10f %.10f\n",(k<nA?"A":"B"),(i%n+.5)/n,(int(i/n)%n+.5)/n,(int(i/n/n)+.5)/n } }
function rnd() { sd=(sd*16807)%2147483647; return sd/2147483647 }     # own generator : srand is ignored by some versions of mawk
