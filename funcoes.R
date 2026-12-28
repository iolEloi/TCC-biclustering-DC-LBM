# Função de gráfico de CCDF para verificação de padrão de Lei de Potências
plotar_ccdf <- function(graus, direcionado = FALSE) {
  tab <- table(graus)
  k_vals <- as.numeric(names(tab))
  # Funcao de sobrevivencia empirica S(k) = P(D >= k)
  S_k <- rev(cumsum(rev(tab))) / sum(tab)
  plot(k_vals, S_k, log = "xy", pch = 19, col = "#E0A57F",
       xlab = "Grau (k, escala log)", ylab = "S(k) = P(D >= k) (escala log)",
       main = "")
}


# Função para aplicação do método estudado no trabalho
rm(list=ls(all=TRUE))

library(parallel)
nc=detectCores()
cl=makeCluster(nc)

ttt=parSapply(cl,1:200,function(reps){
  library(RSpectra)

  calRand=function(A)
  {
    n=sum(A)
    nTrue=apply(A,1,sum)
    nEst=apply(A,2,sum)
    pairA=choose(A,2)
    pairTrue=choose(nTrue,2)
    pairEst=choose(nEst,2)
    adjRand=(sum(pairA)-(sum(pairTrue)*sum(pairEst))/choose(n,2))/(1/2*(sum(pairTrue)+sum(pairEst))-(sum(pairTrue)*sum(pairEst))/choose(n,2))
    a=sum(pairA)
    b=sum(pairTrue)-sum(pairA)
    c=sum(pairEst)-sum(pairA)
    d=choose(n,2)-a-b-c
    Rand=(a+d)/choose(n,2)
    return(list(Rand=Rand, adjRand=adjRand))
  }
  matchLabel=function(trueLabel,myLabel)
  {
    mTrue=max(trueLabel)
    mEst=max(myLabel)
    A=matrix(0,mTrue,mEst)
    for (i in 1:mTrue)
      for (j in 1:mEst)
      {
        A[i,j]=sum((trueLabel==i)&(myLabel==j))

      }
    return(calRand(A))

  }

  # spectral clustering (inicialização)
  r_specc <- function(x, nc, iterations=200, nstart=10){

    d <- 1/sqrt(rowSums(x))
    l <- d * x %*% diag(d)
    xi <- eigs_sym(l, nc, which = "LM")$vectors[,1:nc]
    yi <- xi/sqrt(rowSums(xi^2))
    res <- kmeans(yi, centers=nc, iterations, nstart)

    return(list(.Data=res$cluster, size = res$size))
  }
  M_step=function(q1,q2,theta1,theta2)
  {


    m=dim(A)[1]
    n=dim(A)[2]
    K=dim(q1)[2]
    L=dim(q2)[2]

    rho1=rep(0,K)
    rho2=rep(0,L)

    for (k in 1:K)
    {  rho1[k]=1/m*sum(q1[,k])


    }

    for (l in 1:L)
    {
      rho2[l]=1/n*sum(q2[,l])
    }

    mu_top=matrix(0,K,L)

    for (k in 1:K)
      for (l in 1:L)
        mu_top[k,l]=t(q1[,k])%*%A%*%q2[,l]

    mu_bottom=matrix(0,K,L)
    for (k in 1:K)
      for (l in 1:L)
        mu_bottom[k,l]=(t(theta1)%*%q1[,k])*(t(theta2)%*%q2[,l])

    mu=mu_top/mu_bottom


    return(list(rho1=rho1,rho2=rho2,mu=mu))
  }

  E_step_q1=function(q2,rho1,rho2,mu,theta1,theta2)
  {
    g=-((theta1%*%t(theta2)))%*%q2%*%t(mu)+A%*%q2%*%log(t(mu))+matrix(rep(log(rho1),each=m),nrow=m)
    for (i in 1:m)
    {
      g[i,]=g[i,]-max(g[i,])
    }
    q1=exp(g)
    for (i in 1:m)
    {
      q1[i,]=q1[i,]/sum(q1[i,])
    }
    return(q1)



  }

  E_step_q2=function(q1,rho1,rho2,mu,theta1,theta2)
  {
    g=-((theta2%*%t(theta1)))%*%q1%*%mu+t(A)%*%q1%*%log(mu)+matrix(rep(log(rho2),each=n),nrow=n)
    for (i in 1:n)
    {
      g[i,]=g[i,]-max(g[i,])
    }
    q2=exp(g)
    for (i in 1:n)
    {
      q2[i,]=q2[i,]/sum(q2[i,])
    }
    return(q2)

  }
  EM_outer=function(q1,q2,theta1,theta2)
  {

    e1_est=apply(q1,1,which.max)
    e2_est=apply(q2,1,which.max)
    #cat("adjRand1=",matchLabel(e1,e1_est)$adjRand,"\n")
    #cat("adjRand2=",matchLabel(e2,e2_est)$adjRand,"\n")

    diff=1

    while (diff>1e-3)
    {
      para=M_step(q1,q2,theta1,theta2)

      rho1=para$rho1
      rho2=para$rho2
      mu=para$mu


      q1_new=E_step_q1(q2,rho1,rho2,mu,theta1,theta2)
      diff1=max(abs(q1-q1_new))
      q1=q1_new

      q2_new=E_step_q2(q1,rho1,rho2,mu,theta1,theta2)
      diff2=max(abs(q2-q2_new))
      q2=q2_new

      diff=max(diff1,diff2)

      e1_est=apply(q1,1,which.max)
      e2_est=apply(q2,1,which.max)
      #cat("diff=",diff,"\n")

      #cat("adjRand1=",matchLabel(e1,e1_est)$adjRand,"\n")
      #cat("adjRand2=",matchLabel(e2,e2_est)$adjRand,"\n")

    }
    return(list(e1_est=e1_est,e2_est=e2_est,mu=mu))
  }



  for (sc in 2:5)
  {


    fileName=paste("data",sc,"_",reps,".rdata",sep="")
    load(fileName)

    m=dim(A)[1]
    n=dim(A)[2]
    K=3
    L=4

    e1_init=r_specc(A%*%t(A),K)$.Data
    e2_init=r_specc(t(A)%*%A,L)$.Data


    q1=matrix(0,m,K)
    for (k in 1:K)
      q1[e1_init==k,k]=1

    q2=matrix(0,n,L)
    for (l in 1:L)
      q2[e2_init==l,l]=1

    d_r=as.matrix(rowSums(A),m,1)
    d_c=as.matrix(colSums(A),n,1)

    sumA=sum(A)

    theta1_init=d_r/sqrt(sumA)
    theta2_init=d_c/sqrt(sumA)

    result=EM_outer(q1,q2,theta1_init,theta2_init)

    rand_init1=matchLabel(e1,e1_init)$adjRand
    rand_init2=matchLabel(e2,e2_init)$adjRand

    rand_est1=matchLabel(e1,result$e1_est)$adjRand
    rand_est2=matchLabel(e2,result$e2_est)$adjRand

    fileName=paste("result",sc,"_",reps,".rdata",sep="")

    save(e1_init,e2_init,result,rand_init1,rand_init2,rand_est1,rand_est2,file=fileName)

  }

}
)
stopCluster(cl)


