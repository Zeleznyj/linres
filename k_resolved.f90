module k_resolved
    
use constants
use input, only: input_type, write_input, get_tensor_rank
use k_integrate, only: find_recvecs
use eval_k, only: response_k
use generic_model
use response, only: get_unit_conversion_factor
implicit none

contains

subroutine calculate_k_resolved(inp,model)

    type(input_type), intent(in) :: inp 
    class(gen_model), allocatable, intent(in) :: model

    integer :: k1,k2,k3
    integer :: nk(3),nk1,nk2,normal
    integer :: i,p
    real(dp) :: kf(3),k(3)
    real(dp) :: latt_vecs(3,3)
    real(dp) :: rec_vecs(3,3)
    real(dp) :: vol
    real(dp), allocatable :: X(:,:),X_all3(:,:,:,:,:),X_all2(:,:,:,:)
    real(dp) :: f

    call model%get_latt_vecs(latt_vecs)
    call find_recvecs(latt_vecs,rec_vecs,vol)

    nk = inp%nk

    f = get_unit_conversion_factor(inp,model)

    allocate(X(inp%n_X,inp%n_params))

    open(unit=100,file=inp%k_resolved_input%output_file//'.out',status='replace',access='stream')
    open(unit=101,file=inp%k_resolved_input%output_file//'.spec',status='replace')
    open(unit=102,file=inp%k_resolved_input%output_file//'_test.out')

    write(101,*) 'Version: ', version

    if (inp%k_resolved_input%d == 2) then

        normal = inp%k_resolved_input%normal

        if (normal == 1) then
            nk1 = nk(2)
            nk2 = nk(3)
        elseif (normal == 2) then
            nk1 = nk(1)
            nk2 = nk(3)
        elseif (normal == 2) then
            nk1 = nk(1)
            nk2 = nk(1)
        endif

        allocate(X_all2(nk1,nk2,inp%n_X,inp%n_params))

        do k1=0,nk1-1
            do k2=0,nk2-1

                if (normal == 1) then
                    kf(1) = inp%k_resolved_input%k_fixed
                    kf(2) = dble(k1)/dble(nk1)
                    kf(3) = dble(k2)/dble(nk2)
                elseif (normal == 2) then
                    kf(1) = dble(k1)/dble(nk1)
                    kf(2) = inp%k_resolved_input%k_fixed
                    kf(3) = dble(k2)/dble(nk2)
                elseif (normal == 3) then
                    kf(1) = dble(k1)/dble(nk1)
                    kf(2) = dble(k2)/dble(nk2)
                    kf(3) = inp%k_resolved_input%k_fixed
                endif

                k(:) = kf(1) * rec_vecs(:,1) + kf(2) * rec_vecs(:,2) + &
                    kf(3) * rec_vecs(:,3)

                call response_k(k,model,inp,X)
                X_all2(k1+1,k2+1,:,:) = X

            end do
        end do

        X_all2 = X_all2 * f

        write(100) X_all2
        write(101,*) 'Shape: ', nk1,nk2,inp%n_X,inp%n_params
    endif


    if (inp%k_resolved_input%d == 3) then

        allocate(X_all3(nk(1),nk(2),nk(3),inp%n_X,inp%n_params))

        do k1=0,nk(1)-1
            do k2=0,nk(2)-1
                do k3=0,nk(3)-1

                    kf(1) = dble(k1)/dble(nk(1))
                    kf(2) = dble(k2)/dble(nk(2))
                    kf(3) = dble(k3)/dble(nk(3)) 

                    k(:) = kf(1) * rec_vecs(:,1) + kf(2) * rec_vecs(:,2) + &
                        kf(3) * rec_vecs(:,3)

                    call response_k(k,model,inp,X)
                    X_all3(k1+1,k2+1,k3+1,:,:) = X

                end do
            end do
        end do

        X_all3 = X_all3 * f
        write(100) X_all3
        write(101,*) 'Shape: ', nk(1),nk(2),nk(3),inp%n_X,inp%n_params

!        do k1=1,nk(1)
!            do k2=1,nk(2)
!                do k3=1,nk(3)
!                    do i=1,inp%n_X
!                        do p=1,inp%n_params
!                            write(102,*) k1,k2,k3,i,p,X_all3(k1,k2,k3,i,p)
!                        end do
!                    end do
!                end do
!            end do
!        end do

    endif

    write(101,*) 'k-dimension: ', inp%k_resolved_input%d
    write(101,*) 'Tensor rank: ', get_tensor_rank(inp)
    write(101,*) 'n_params: ', inp%n_params
    
    write(101,*) 'Params order: (n_param: n_formula,n_E_F,n_gamma,n_proj)'
    do p=1,inp%n_params
        write(101,*) p,':',inp%params%get(p)
    end do

end subroutine


end module
