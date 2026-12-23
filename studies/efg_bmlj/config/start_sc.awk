# simple cubic start : 1000 ions (800 A, 200 B at random sites), density rho
BEGIN { srand(seed); n=10; N=n*n*n; a=(N/rho)^(1/3)
  for(i=0;i<N;i++) p[i]=i
  for(i=N-1;i>0;i--){ j=int(rand()*(i+1)); t=p[i]; p[i]=p[j]; p[j]=t }
  print N; print "BMLJ"
  printf "%.12f 0.0 0.0\n0.0 %.12f 0.0\n0.0 0.0 %.12f\n",a,a,a
  print 2; print "A B"; print 800,200; print "Direct"
  for(k=0;k<N;k++){ i=p[k]; printf "%s %.10f %.10f %.10f\n",(k<800?"A":"B"),(i%n+.5)/n,(int(i/n)%n+.5)/n,(int(i/n/n)+.5)/n } }
