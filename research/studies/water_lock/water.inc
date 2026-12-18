! Methane and nitrous oxide absorption relative to the year 29 background.
! Table indexed by temperature (K) and path, top to bottom. Down is positive.
      subroutine trace_flux(trans)
      use radmod, only: nhor,nlev,nlep,dt,dftu,dftd,dlwfl
      implicit none
      real, intent(in) :: trans(nhor,nlev)
      real, save :: table(50:400,nlev,nlev)
      logical, save :: first=.true.,active=.false.
      real :: dux(nhor,nlep),ddx(nhor,nlep),mask(nhor),w(nhor,nlep),v(4),delta(nhor,2)
      real :: change(nhor,2)
      common /atlas_correction/ change
      integer :: ix(nhor,nlep),i,j,k,h,u,m,l,seq(4)
      if(first) then
        inquire(file='trace_table.dat',exist=active)
        if(active) then
          open(newunit=u,file='trace_table.dat',status='old',action='read')
          do i=1,nlev
            do j=i,nlev
              read(u,*) m,l,table(:,i,j)
              if(m/=i.or.l/=j.or.minval(table(:,i,j))<0.) error stop 'trace path'
            enddo
          enddo
          close(u)
        endif
        first=.false.
      endif
      change=0.
      if(.not.active) return
      if(minval(dt)<50..or.maxval(dt)>400.) error stop 'outside infrared grid'
      ix=min(399,int(dt))
      w=dt-ix
      dux=0.
      ddx=0.
      do i=1,nlev
        mask=1.
        do j=i,nlev
          mask=mask*trans(:,j)
          seq=[j+1,j,i,max(1,i-1)]
          do h=1,nhor
            do m=1,4
              l=seq(m)
              k=ix(h,l)
              v(m)=table(k,i,j)+w(h,l)*(table(k+1,i,j)-table(k,i,j))
            enddo
            if(i==1) v(4)=0.
            delta(h,1)=v(1)-v(2)
            delta(h,2)=v(3)-v(4)
          enddo
          dux(:,i)=dux(:,i)+mask*delta(:,1)
          ddx(:,j+1)=ddx(:,j+1)+mask*delta(:,2)
        enddo
      enddo
      dftu=dftu+dux
      dftd=dftd+ddx
      dlwfl=dlwfl+dux+ddx
      change(:,1)=dux(:,1)
      change(:,2)=ddx(:,nlep)
      end subroutine trace_flux

! Record all-sky layer means while the radiation scheme's cloud mass is live.
      subroutine atlas_sample
      use radmod, only: nhor,nlev,nlep,dt,dq,dp,du,dv,dw,dql,dcc,sigma,supplied_ice, &
                        gascon,mypid,nstep,gmuz,cloud_recipe
      implicit none
      integer, parameter :: count=13,nfield=12
      real, save :: accum(nhor,nlev,nfield)=0.,flat(nhor,3)=0.
      integer, save :: n=0,unit
      logical, save :: first=.true.
      integer :: k,h
      real :: p,t,q,rho,cm,f,es,eps,e,change(nhor,2)
      common /atlas_correction/ change
      character(len=64) :: filename
      if(first) then
        if(cloud_recipe/=2) error stop 'atlas requires ascent clouds'
        write(filename,'("sky_",i0,".bin")') mypid
        open(newunit=unit,file=filename,status='new',action='write',access='stream',form='unformatted')
        write(unit) 'TLSKY001',int([mypid,nhor,nlev,nfield,count,nstep],4)
        first=.false.
      endif
      eps=gascon/461.5
      do k=1,nlev
        do h=1,nhor
          p=dp(h)*sigma(k)
          t=dt(h,k)
          q=max(0.,dq(h,k))
          rho=p/(gascon*t*(1.+.608*q))
          cm=1000.*rho*max(0.,dql(h,k))*dcc(h,k)
          f=supplied_ice(h,k)
          e=p*q/(eps+(1.-eps)*q)
          es=611.2*exp(2.5e6/461.5*(1./273.16-1./t))
          accum(h,k,:)=accum(h,k,:)+[t,p,q,1000.*rho*q,100.*e/es,max(0.,es-e), &
                      cm*(1.-f),cm*f,dcc(h,k),du(h,k),dv(h,k),dw(h,k)]
        enddo
      enddo
      flat(:,1)=flat(:,1)+gmuz
      flat(:,2:3)=flat(:,2:3)+change
      n=n+1
      if(n==count) then
        write(unit) real(accum/count,4),real(flat/count,4)
        accum=0.
        flat=0.
        n=0
      endif
      end subroutine atlas_sample
