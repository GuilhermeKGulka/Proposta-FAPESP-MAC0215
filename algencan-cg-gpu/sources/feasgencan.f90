module bmfeasgencan

  ! algencan-cg-gpu: o Gencan com CG (modgencan + lssit) no lugar do Gencan com
  ! MA57 (bmgencan + lss), como em algencan.f90; ver ../CHANGELOG.md
  use lssit, only: lssit_type,lssitini,lssitend
  use memev, only: memev_type,memeviniconstr,memevendconstr,memevscaleconstr,memevalc,memevalj
  use modgencan, only: gencanb,genuncb
  use iso_c_binding, only: c_ptr,c_loc,c_f_pointer
  
  implicit none

  interface
     subroutine fsub(n,x,f,ierr,pdata)
       use iso_c_binding, only: c_ptr
       implicit none
       integer, intent(in) :: n
       real(kind=8), intent(in) :: x(n)
       real(kind=8), intent(out) :: f 
       integer, intent(inout) :: ierr
       type(c_ptr), optional, intent(in) :: pdata
     end subroutine fsub

     subroutine gsub(n,x,g,ierr,pdata)
       use iso_c_binding, only: c_ptr
       implicit none
       integer, intent(in) :: n
       real(kind=8), intent(in) :: x(n)
       real(kind=8), intent(out) :: g(n)
       integer, intent(inout) :: ierr
       type(c_ptr), optional, intent(in) :: pdata
     end subroutine gsub

     subroutine csub(n,x,m,p,c,ierr,pdata)
       use iso_c_binding, only: c_ptr
       implicit none
       integer, intent(in) :: m,n,p
       real(kind=8), intent(in) :: x(n)
       real(kind=8), intent(out) :: c(m+p) 
       integer, intent(inout) :: ierr
       type(c_ptr), optional, intent(in) :: pdata
     end subroutine csub

     subroutine jsub(n,x,m,p,ind,jsorted,jsta,jlen,lim,jvar,jval,ierr,pdata)
       use iso_c_binding, only: c_ptr
       implicit none
       integer, intent(in) :: lim,m,n,p
       logical, intent(in) :: ind(m+p)
       real(kind=8), intent(in) :: x(n)
       logical, intent(out) :: jsorted(m+p)
       integer, intent(out) :: jsta(m+p),jlen(m+p),jvar(lim)
       real(kind=8), intent(out) :: jval(lim)
       integer, intent(inout) :: ierr
       type(c_ptr), optional, intent(in) :: pdata
     end subroutine jsub

     subroutine hlsub(n,x,m,p,lambda,lim,inclf,hlnnz,hlrow,hlcol,hlval,ierr,pdata)
       use iso_c_binding, only: c_ptr
       implicit none
       logical, intent(in) :: inclf
       integer, intent(in) :: m,n,lim,p
       real(kind=8), intent(in) :: lambda(m+p),x(n)
       integer, intent(out) :: hlnnz
       integer, intent(out) :: hlrow(lim),hlcol(lim)
       real(kind=8), intent(out) :: hlval(lim)
       integer, intent(inout) :: ierr
       type(c_ptr), optional, intent(in) :: pdata
     end subroutine hlsub
  end interface

  type, private :: feas_type
     ! algencan-cg-gpu: sem avoidhsqf, nmin, jdenmax e hdenmax (escolha entre a
     ! Hessiana explicita e a aumentada, que so servia a MA57)
     real(kind=8) :: epsfeas
     logical, dimension(:), pointer :: workl
     real(kind=8), dimension(:), pointer :: workr
     type(memev_type), pointer :: memev
     ! algencan-cg-gpu: lssit do subproblema (J^T J sem montar, ver evalhsqf)
     type(lssit_type), pointer :: lssit => null()
  end type feas_type
  
  private
  
  ! SCALAR PARAMETERS
  integer, parameter :: lrgstint = huge( 1 )
  real(kind=8), parameter :: lrgstreal = huge( 1.0d0 )
  
  public :: feasgencan,feasgenunc,feasgencanb,feasgenuncb

contains

  ! *****************************************************************
  ! *****************************************************************

  subroutine feasgenunc(evalc,evalj,evalhl,jnnzmax,hlnnzmax,n,x,m,p, &
       epsfeas,maxit,scale,extallowed,csupn,sqf,nsqf,nsqfpsupn,iter, &
       ierr,istop,pdata)

    implicit none
    
    ! PROCEDURES
    procedure(csub) :: evalc
    procedure(jsub) :: evalj
    procedure(hlsub) :: evalhl

    ! SCALAR ARGUMENTS
    logical, intent(in) :: extallowed,scale
    integer, intent(in) :: hlnnzmax,jnnzmax,m,maxit,n,p
    integer, intent(out) :: ierr,istop,iter
    real(kind=8), intent(in) :: epsfeas
    real(kind=8), intent(out) :: csupn,nsqfpsupn,sqf
    type(c_ptr), optional, intent(in) :: pdata

    ! ARRAY ARGUMENTS
    real(kind=8), intent(inout) :: x(n)
    real(kind=8), intent(out) :: nsqf(n)

    ! LOCAL SCALARS
    type(memev_type) :: memev
    type(lssit_type) :: lssit

    ierr = 0

    ! algencan-cg-gpu: lssit no lugar do lss (MA57)
    call lssitini(evalnsqf,.true.,hlnnzmax,0,n,0,0,lssit)

    call memeviniconstr(evalc,evalj,evalhl,jnnzmax,n,m,p,memev,pdata)    

    if ( scale ) then
       call memevscaleconstr(memev,n,x,m,p,ierr)
       if ( ierr .ne. 0 ) return
    end if

    call feasgenuncb(lssit,memev,n,x,m,p,epsfeas,maxit, &
         extallowed,sqf,nsqf,nsqfpsupn,iter,ierr,istop)
    
    if ( ierr .ne. 0 ) return

    call memevalc(n,x,ierr,memev)
    if ( ierr .ne. 0 ) return
    
    csupn = max( maxval( abs( memev%c(1:m) ) ), maxval( max( 0.0d0, memev%c(m+1:m+p) ) ) )
    
    call memevendconstr(memev)
    
    call lssitend(lssit)
    
  end subroutine feasgenunc
  
  ! *****************************************************************
  ! *****************************************************************

  subroutine feasgenuncb(lssit,memev,n,x,m,p,epsfeas,maxit, &
       extallowed,sqf,nsqf,nsqfpsupn,iter,ierr,istop)

    implicit none

    ! SCALAR ARGUMENTS
    logical, intent(in) :: extallowed
    integer, intent(in) :: m,maxit,n,p
    integer, intent(out) :: ierr,istop,iter
    real(kind=8), intent(in) :: epsfeas
    real(kind=8), intent(out) :: nsqfpsupn,sqf
    type(memev_type), intent(inout), target :: memev
    type(lssit_type), intent(inout), target :: lssit

    ! ARRAY ARGUMENTS
    real(kind=8), intent(inout) :: x(n)
    real(kind=8), intent(out) :: nsqf(n)

    ! LOCAL SCALARS
    logical :: hfixstr
    real(kind=8) :: epsopt,ftarget
    type(feas_type), target :: feas

    ! LOCAL ARRAYS
    logical, target :: workl(m+p)
    real(kind=8), target :: workr(m+p)

    feas%epsfeas = epsfeas
    feas%workr => workr(1:m+p)
    feas%workl => workl(1:m+p)
    feas%memev => memev
    feas%lssit => lssit

    hfixstr = .false.
    epsopt = 0.0d0
    ftarget = 0.0d0

    ! algencan-cg-gpu: truehp = .true. no lugar de hfixstr; precond = .true.
    call genuncb(evalsqf,evalnsqf,evalhsqf,.true.,n,x,sqf,nsqf,nsqfpsupn, &
         lssit,ftarget,epsopt,maxit,extallowed,.true.,iter,ierr,istop,evalstp,pdata=c_loc(feas))
    
  end subroutine feasgenuncb
  
  ! *****************************************************************
  ! *****************************************************************

  subroutine feasgencan(evalc,evalj,evalhl,jnnzmax,hlnnzmax,n,x,lind, &
       lbnd,uind,ubnd,m,p,epsfeas,maxit,scale,extallowed,csupn,sqf,nsqf, &
       nsqfpsupn,iter,ierr,istop,pdata)

    implicit none
    
    ! PROCEDURES
    procedure(csub) :: evalc
    procedure(jsub) :: evalj
    procedure(hlsub) :: evalhl

    ! SCALAR ARGUMENTS
    logical, intent(in) :: extallowed,scale
    integer, intent(in) :: hlnnzmax,jnnzmax,m,maxit,n,p
    integer, intent(out) :: ierr,istop,iter
    real(kind=8), intent(in) :: epsfeas
    real(kind=8), intent(out) :: csupn,nsqfpsupn,sqf
    type(c_ptr), optional, intent(in) :: pdata

    ! ARRAY ARGUMENTS
    logical, intent(in) :: lind(n),uind(n)
    real(kind=8), intent(in) :: lbnd(n),ubnd(n)
    real(kind=8), intent(inout) :: x(n)
    real(kind=8), intent(out) :: nsqf(n)

    ! LOCAL SCALARS
    type(memev_type) :: memev
    type(lssit_type) :: lssit

    ierr = 0

    ! algencan-cg-gpu: lssit no lugar do lss (MA57)
    call lssitini(evalnsqf,.true.,hlnnzmax,0,n,0,0,lssit)

    call memeviniconstr(evalc,evalj,evalhl,jnnzmax,n,m,p,memev,pdata)    

    if ( scale ) then
       call memevscaleconstr(memev,n,x,m,p,ierr)
       if ( ierr .ne. 0 ) return
    end if

    call feasgencanb(lssit,memev,n,x,lind,lbnd,uind,ubnd,m,p,epsfeas, &
       maxit,extallowed,sqf,nsqf,nsqfpsupn,iter,ierr,istop)
    
    if ( ierr .ne. 0 ) return

    call memevalc(n,x,ierr,memev)
    if ( ierr .ne. 0 ) return
    
    csupn = max( maxval( abs( memev%c(1:m) ) ), maxval( max( 0.0d0, memev%c(m+1:m+p) ) ) )
    
    call memevendconstr(memev)
    
    call lssitend(lssit)
    
  end subroutine feasgencan
  
  ! *****************************************************************
  ! *****************************************************************

  subroutine feasgencanb(lssit,memev,n,x,lind,lbnd,uind,ubnd,m,p,epsfeas, &
       maxit,extallowed,sqf,nsqf,nsqfpsupn,iter,ierr,istop)

    implicit none
    
    ! SCALAR ARGUMENTS
    logical, intent(in) :: extallowed
    integer, intent(in) :: m,maxit,n,p
    integer, intent(out) :: ierr,istop,iter
    real(kind=8), intent(in) :: epsfeas
    real(kind=8), intent(out) :: nsqfpsupn,sqf
    type(memev_type), intent(inout), target :: memev
    type(lssit_type), intent(inout), target :: lssit

    ! ARRAY ARGUMENTS
    logical, intent(in) :: lind(n),uind(n)
    real(kind=8), intent(in) :: lbnd(n),ubnd(n)
    real(kind=8), intent(inout) :: x(n)
    real(kind=8), intent(out) :: nsqf(n)

    ! LOCAL SCALARS
    logical :: hfixstr
    real(kind=8) :: epsopt,ftarget
    type(feas_type), target :: feas

    ! LOCAL ARRAYS
    logical, target :: workl(m+p)
    real(kind=8), target :: workr(m+p)

    feas%epsfeas = epsfeas
    feas%workr => workr(1:m+p)
    feas%workl => workl(1:m+p)
    feas%memev => memev
    feas%lssit => lssit

    hfixstr = .false.
    epsopt = 0.0d0
    ftarget = 0.0d0

    ! algencan-cg-gpu: truehp = .true. no lugar de hfixstr; precond = .true.
    call gencanb(evalsqf,evalnsqf,evalhsqf,.true.,n,x,lind,lbnd,uind,ubnd, &
         sqf,nsqf,nsqfpsupn,lssit,ftarget,epsopt,maxit,extallowed,.true.,iter,ierr, &
         istop,evalstp,pdata=c_loc(feas))
    
  end subroutine feasgencanb
  
  ! *****************************************************************
  ! *****************************************************************

  ! algencan-cg-gpu: o stpsub do modgencan recebe tambem iter (nao usado aqui)
  subroutine evalstp(n,x,gsupn,iter,inhdefstp,stp,ierr,feasptr)

    implicit none

    ! SCALAR ARGUMENTS
    integer, intent(in) :: n,iter
    real(kind=8), intent(in) :: gsupn
    logical, intent(out) :: inhdefstp,stp 
    integer, intent(inout) :: ierr
    type(c_ptr), optional, intent(in) :: feasptr
    
    ! ARRAY ARGUMENTS
    real(kind=8), intent(in) :: x(n)

    ! LOCAL SCALARS
    integer :: m,p
    real(kind=8) :: csupn
    type(feas_type), pointer :: feas
    type(memev_type), pointer :: memev
    
    call c_f_pointer(feasptr,feas)
    memev => feas%memev
    
    call memevalc(n,x,ierr,memev)
    if ( ierr .ne. 0 ) return
    
    m = memev%m
    p = memev%p

    csupn = max( maxval( abs( memev%c(1:m) ) ), maxval( max( 0.0d0, memev%c(m+1:m+p) ) ) )

    inhdefstp = .false.
    
    if ( csupn .le. feas%epsfeas .or. ( csupn .gt. sqrt( feas%epsfeas ) .and. &
         gsupn .le. feas%epsfeas * sqrt( feas%epsfeas ) ) ) then
       stp = .true.
    else
       stp = .false.
    end if
    
    open(20,file='solver-interrupted-tabline.txt')
    write(20,9000) n,m+p,csupn
    close(20)
  
9000 format(2(1X,I6),1X,1P,D7.1)

  end subroutine evalstp

  ! *****************************************************************
  ! *****************************************************************

  subroutine evalsqf(n,x,sqf,ierr,feasptr)

    implicit none
    
    ! SCALAR ARGUMENTS
    integer, intent(in) :: n
    real(kind=8), intent(out) :: sqf
    integer, intent(inout) :: ierr
    type(c_ptr), optional, intent(in) :: feasptr
    
    ! ARRAY ARGUMENTS
    real(kind=8), intent(in) :: x(n)

    ! LOCAL SCALARS
    integer :: m,p
    type(feas_type), pointer :: feas
    type(memev_type), pointer :: memev

    if ( .not. present( feasptr ) ) then
       write(*,*) 'There is something wrong in evalsqf.'
       stop
    end if
    
    call c_f_pointer(feasptr,feas)
    memev => feas%memev
    
    call memevalc(n,x,ierr,memev)
    if ( ierr .ne. 0 ) return
    
    m = memev%m
    p = memev%p

    sqf = 0.5d0 * ( sum( memev%c(1:m) ** 2 ) + sum( max( 0.0d0, memev%c(m+1:m+p) ) ** 2 ) )

  end subroutine evalsqf
  
  ! *****************************************************************
  ! *****************************************************************

  subroutine evalnsqf(n,x,nsqf,ierr,feasptr)

    implicit none
    
    ! SCALAR ARGUMENTS
    integer, intent(in) :: n
    integer, intent(inout) :: ierr
    type(c_ptr), optional, intent(in) :: feasptr

    ! ARRAY ARGUMENTS
    real(kind=8), intent(in) :: x(n)
    real(kind=8), intent(out) :: nsqf(n)

    ! LOCAL SCALARS
    integer :: a,b,j,m,p
    type(feas_type), pointer :: feas
    type(memev_type), pointer :: memev

    if ( .not. present( feasptr ) ) then
       write(*,*) 'There is something wrong in evalnsqf.'
       stop
    end if
    
    call c_f_pointer(feasptr,feas)
    memev => feas%memev

    call memevalc(n,x,ierr,memev)
    if ( ierr .ne. 0 ) return
    
    m = memev%m
    p = memev%p

    feas%workr(1:m) = memev%c(1:m)
    feas%workr(m+1:m+p) = max( 0.0d0, memev%c(m+1:m+p) )

    feas%workl(1:m+p) = feas%workr(1:m+p) .ne. 0.0d0

    nsqf(1:n) = 0.0d0

    if ( any( feas%workl(1:m+p) ) ) then
       call memevalj(n,x,m,p,feas%workl,ierr,memev)
       if ( ierr .ne. 0 ) return

       do j = 1,m + p
          if ( feas%workr(j) .ne. 0.0d0 ) then
             a = memev%jsta(j)
             b = a + memev%jlen(j) - 1
             nsqf(memev%jvar(a:b)) = nsqf(memev%jvar(a:b)) + feas%workr(j) * memev%jval(a:b)
          end if
       end do
    end if

  end subroutine evalnsqf
  
  ! *****************************************************************
  ! *****************************************************************

  subroutine evalhsqf(n,x,lim,hsqfnnz,hsqfrow,hsqfcol,hsqfval,ierr,feasptr)

    implicit none
    
    ! SCALAR ARGUMENTS
    integer, intent(in) :: lim,n
    integer, intent(inout) :: ierr
    integer, intent(out) :: hsqfnnz
    type(c_ptr), optional, intent(in) :: feasptr
    
    ! ARRAY ARGUMENTS
    real(kind=8), intent(in) :: x(n)
    integer, intent(out) :: hsqfcol(lim),hsqfrow(lim)
    real(kind=8), intent(out) :: hsqfval(lim)

    ! LOCAL SCALARS
    integer :: a,b,hcnnz,j,k,m,p
    type(feas_type), pointer :: feas
    type(memev_type), pointer :: memev

    if ( .not. present( feasptr ) ) then
       write(*,*) 'There is something wrong in evalhsqf.'
       stop
    end if
    
    call c_f_pointer(feasptr,feas)
    memev => feas%memev

    call memevalc(n,x,ierr,memev)
    if ( ierr .ne. 0 ) return
    
    m = memev%m
    p = memev%p

    feas%workr(1:m) = memev%c(1:m)
    feas%workr(m+1:m+p) = max( 0.0d0, memev%c(m+1:m+p) )

    if ( memev%pdatapresent ) then
       call memev%evalhl(n,x,m,p,feas%workr,lim,.false.,hcnnz,hsqfrow,hsqfcol,hsqfval,ierr, &
            memev%pdata)
    else
       call memev%evalhl(n,x,m,p,feas%workr,lim,.false.,hcnnz,hsqfrow,hsqfcol,hsqfval,ierr)
    end if

    hsqfnnz = hcnnz
    
    if ( ierr .ne. 0 ) return
          
    feas%workl(1:m+p) = feas%workr(1:m+p) .ne. 0.0d0

    ! algencan-cg-gpu: como no evalhal, J^T J nao e montado; a Hessiana de
    ! (1/2)||c||^2 e Sum c_j Hc_j (acima) + J^T J, com o J (nao escalado, como
    ! no original) no lssit, em modo nao comprimido, rho = 1. No original, aqui
    ! se montava J^T J (ou a matriz aumentada) para a MA57; saem tambem as
    ! rotinas collapse e removenull.
    if ( any( feas%workl(1:m+p) ) ) then
       call memevalj(n,x,m,p,feas%workl,ierr,memev)
       if ( ierr .ne. 0 ) return
    end if

    associate ( ls => feas%lssit )
      ls%compressed = .false.
      ls%rho = 1.0d0
      k = 0
      do j = 1,m + p
         ls%jsta(j) = k + 1
         ls%jlen(j) = 0
         ls%constrin(j) = feas%workl(j)
         if ( feas%workl(j) ) then
            a = memev%jsta(j)
            b = a + memev%jlen(j) - 1
            ls%jlen(j) = memev%jlen(j)
            ls%jvar(k+1:k+memev%jlen(j)) = memev%jvar(a:b)
            ls%jval(k+1:k+memev%jlen(j)) = memev%jval(a:b)
            k = k + memev%jlen(j)
         end if
      end do
      ls%jne = k
    end associate

  end subroutine evalhsqf

end module bmfeasgencan
