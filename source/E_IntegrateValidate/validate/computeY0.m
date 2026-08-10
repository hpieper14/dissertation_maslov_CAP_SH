function Y0 = computeY0(A,a_bar,b,params,N,v,del,nz,Lbvp)

    finitepart = A*chebF(a_bar,v,b,N,Lbvp,params,nz); %Compute first sum in lemma 8.1

    Y0s = zeros(1,4)*intval(0);

    for i = 1:4
        Y0s(1) = vectorDelta1norm(finitepart(1:N),del);
        Y0s(2) = vectorDelta1norm(finitepart(N+1:2*N),del);
        Y0s(3) = vectorDelta1norm(finitepart(2*N+1:3*N),del);
        Y0s(4) = vectorDelta1norm(finitepart(3*N+1:4*N),del);
    end

    %The tail will be contained in the above if 3*nz \leq N
    if 3*nz > N %If the nonzero order gives a tail bigger than N then compute that too

        a_bar3 = a_bar(2*N+1:2*N + nz);
        prod_2 = chebstar2fft(b(1:nz),a_bar3);

        prod_3 = chebstar2fft(b(1:nz),prod_2);
        prod_2 = [prod_2; zeros(length(prod_3) - length(prod_2),1)];

        y3tail = params.nu * prod_2 - 3*prod_3;
        
        y3tail=y3tail./(2:(3*nz+1));
        y3tail(1:N)=0*y3tail(1:N);
    
        y3tail_sum = vectorDelta1norm(y3tail,del);
    
        Y0s(3) = Y0s(3) + y3tail_sum; %Nonlinearity only appears in the third sequence

    end

    Y0 = max(Y0s);


end

