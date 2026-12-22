module generic_model
use input, only: read_structure
use eval_k_helpers, only: eigen, mat_ele, mat_ele_vec, op_ele, tic, toc

integer, parameter,private :: dp=kind(0.d0)

type, abstract :: gen_model
    integer :: n_orb
    integer :: f_type
    !true for models in a non-orthogonal basis (overlap S /= 1); such models
    !override diagonalize, velocity_ele and band_curvature
    logical :: nonorth = .false.
    contains
        procedure(init_Int), deferred :: init
        procedure(create_smat_Int), deferred :: create_smat
        procedure(create_Hk_Int), deferred :: create_Hk
        procedure(create_vk_Int), deferred :: create_vk
        procedure(create_vk_dk_Int), deferred :: create_vk_dk
        procedure(def_projs_Int), deferred :: def_projs
        procedure :: get_latt_vecs
        procedure :: create_lmat
        procedure :: diagonalize
        procedure :: velocity_ele
        procedure :: spin_ele
        procedure :: band_curvature
        procedure :: report
end type

abstract interface 

    subroutine init_Int(self)
        import gen_model
        class(gen_model) :: self
    end subroutine

    subroutine create_smat_Int(self,k,smat,atom)
        import gen_model
        import dp
        class(gen_model) :: self
        real(dp), intent(in) :: k(3)
        complex(dp), allocatable, intent(out) :: smat(:,:,:)
        integer, optional, intent(in) :: atom
    end subroutine

    subroutine create_Hk_Int(self,k,Hk)
        import gen_model
        import dp
        class(gen_model) :: self
        real(dp), intent(in) :: k(3)
        complex(dp), allocatable, intent(out) :: Hk(:,:)
    end subroutine

    subroutine create_vk_Int(self,k,vk,ind)
        import gen_model
        import dp
        class(gen_model) :: self
        real(dp), intent(in) :: k(3)
        complex(dp), allocatable, intent(out) :: vk(:,:,:)
        integer, intent(in), optional :: ind
    end subroutine

    subroutine create_vk_dk_Int(self,k,vk_dk)
        import gen_model
        import dp
        class(gen_model) :: self
        real(dp), intent(in) :: k(3)
        complex(dp), allocatable, intent(out) :: vk_dk(:,:,:,:)
    end subroutine

    subroutine def_projs_Int(self,projs)
        use input, only: projs_type
        import gen_model
        class(gen_model) :: self
        type(projs_type), intent(in) :: projs
    end subroutine

end interface

contains
    subroutine get_latt_vecs(self,latt_vecs)
        class(gen_model) :: self
        real(dp) :: latt_vecs(3,3)

        call read_structure(latt_vecs)
    end subroutine

    subroutine create_lmat(self,k,lmat,atom)
        class(gen_model) :: self
        real(dp), intent(in) :: k(3)
        complex(dp), allocatable, intent(out) :: lmat(:,:,:)
        integer, optional, intent(in) :: atom

        stop "Orbital angular momentum is not implemented"
    end subroutine

    subroutine report(self)
        !--------------------------------------------------------------------------
        !End-of-run report of model-specific statistics. Collective: called by all
        !ranks at the end of linres. Default: nothing.
        !--------------------------------------------------------------------------
        class(gen_model) :: self
    end subroutine

    subroutine diagonalize(self,k,w,evecs,times)
        !--------------------------------------------------------------------------
        !Eigenvalues and eigenvectors at point k.
        !
        !Default implementation for orthogonal models: H(k) from create_Hk and a
        !standard Hermitian eigenproblem. Non-orthogonal models override this
        !(generalized eigenproblem H C = S C E, with C^dagger S C = 1).
        !
        !Args:
        !   k: the k-point
        !   times: optional timing array; slot 7 (build H) and 8 (diagonalize)
        !
        !Returns:
        !   w: eigenvalues
        !   evecs: eigenvectors, stored as columns
        !--------------------------------------------------------------------------
        class(gen_model) :: self
        real(dp), intent(in) :: k(3)
        real(dp), allocatable, intent(out) :: w(:)
        complex(dp), allocatable, intent(out) :: evecs(:,:)
        real(dp), optional, intent(inout) :: times(10,2)

        call tic(times,7)
        call self%create_Hk(k,evecs)
        call toc(times,7)

        call tic(times,8)
        call eigen(evecs,w)
        call toc(times,8)
    end subroutine

    subroutine velocity_ele(self,k,w,evecs,v_ele)
        !--------------------------------------------------------------------------
        !Matrix elements of the velocity operator in the eigenbasis.
        !
        !Default implementation: v_ele(:,:,a) = evecs^dagger create_vk(:,:,a) evecs.
        !Units are those of create_vk (Angstrom/s).
        !
        !Args:
        !   k: the k-point
        !   w: eigenvalues at k (unused by the default implementation)
        !   evecs: eigenvectors at k (columns), as returned by diagonalize
        !
        !Returns:
        !   v_ele(n,m,a): <n|v_a|m>, shape (n,n,3)
        !--------------------------------------------------------------------------
        class(gen_model) :: self
        real(dp), intent(in) :: k(3), w(:)
        complex(dp), intent(in) :: evecs(:,:)
        complex(dp), intent(out) :: v_ele(:,:,:)

        complex(dp), allocatable :: vk(:,:,:)

        call self%create_vk(k,vk)
        call mat_ele_vec(vk,evecs,v_ele)
    end subroutine

    subroutine spin_ele(self,k,evecs,s_ele,atom)
        !--------------------------------------------------------------------------
        !Matrix elements of the spin operator in the eigenbasis.
        !
        !Default implementation: s_ele(:,:,a) = evecs^dagger create_smat(:,:,a) evecs,
        !using the sparsity of the spin operator where there is one.
        !
        !Args:
        !   k: the k-point
        !   evecs: eigenvectors at k (columns), as returned by diagonalize
        !   atom (optional): projection, as in create_smat
        !
        !Returns:
        !   s_ele(n,m,a): <n|sigma_a|m>, shape (n,n,3), not rotated
        !--------------------------------------------------------------------------
        class(gen_model) :: self
        real(dp), intent(in) :: k(3)
        complex(dp), intent(in) :: evecs(:,:)
        complex(dp), intent(out) :: s_ele(:,:,:)
        integer, optional, intent(in) :: atom

        complex(dp), allocatable :: smat(:,:,:)
        integer :: i

        call self%create_smat(k,smat,atom)
        do i=1,3
            call op_ele(smat(:,:,i),evecs,s_ele(:,:,i))
        end do
    end subroutine

    subroutine band_curvature(self,k,w,evecs,v_ele,curv)
        !--------------------------------------------------------------------------
        !Band curvature 1/hbar^2 d^2 E_n / dk_j dk_l for every band.
        !
        !Default implementation (second-order perturbation theory):
        !   curv(n,j,l) = Re[vdk_ele(n,n,j,l)]
        !       + sum_{m/=n} 2 Re(v_ele(n,m,j) v_ele(m,n,l)) / (w(n)-w(m))
        !with vdk_ele = evecs^dagger create_vk_dk(:,:,j,l) evecs. Degenerate pairs
        !(abs(w(n)-w(m))/abs(w(n)+w(m)) <= 1000*machine epsilon) are skipped.
        !
        !Args:
        !   k: the k-point
        !   w: eigenvalues at k
        !   evecs: eigenvectors at k (columns)
        !   v_ele: velocity matrix elements in the eigenbasis, as from velocity_ele
        !
        !Returns:
        !   curv(n,j,l): shape (n,3,3), units of v^2/energy (Angstrom^2/(eV s^2))
        !--------------------------------------------------------------------------
        class(gen_model) :: self
        real(dp), intent(in) :: k(3), w(:)
        complex(dp), intent(in) :: evecs(:,:), v_ele(:,:,:)
        real(dp), intent(out) :: curv(:,:,:)

        complex(dp), allocatable :: vk_dk(:,:,:,:), tmp(:,:)
        real(dp) :: machine_eps
        integer :: n, m, j, l, n_wann

        n_wann = size(w)
        machine_eps = epsilon(machine_eps)
        allocate(tmp(n_wann,n_wann))

        call self%create_vk_dk(k,vk_dk)

        !curv is symmetric in j,l and only the diagonal of vdk_ele is needed
        do l=1,3
            do j=1,l
                call zgemm('N','N',n_wann,n_wann,n_wann,(1.0d0,0.0d0),vk_dk(1,1,j,l),n_wann, &
                    evecs,n_wann,(0.0d0,0.0d0),tmp,n_wann)
                do n=1,n_wann
                    curv(n,j,l) = dble(dot_product(evecs(:,n),tmp(:,n)))
                    do m=1,n_wann
                        if (n /= m) then
                            !we have to get rid of degenerate states, otherwise this would diverge
                            if ( abs(w(n)-w(m)) / abs(w(n)+w(m)) > 1000 * machine_eps ) then
                                !v_ele(n,m,j)*v_ele(m,n,l) for Hermitian v
                                curv(n,j,l) = curv(n,j,l) + 2 * dble(conjg(v_ele(m,n,j))*v_ele(m,n,l)) / (w(n)-w(m))
                            end if
                        end if
                    end do
                    curv(n,l,j) = curv(n,j,l)
                end do
            end do
        end do
    end subroutine

end module
