function tab=wi_hamiltonian_decay(HR,dims,cell_bohr)
%WI_HAMILTONIAN_DECAY Expand Nyquist halves as used by the shared interpolant.
% Frobenius/max norms are phase invariant, including shifted-grid origin phase.
[a,b,c]=ndgrid(center(dims(1)),center(dims(2)),center(dims(3)));
R=[a(:) b(:) c(:)]; J=size(HR,4); H=reshape(HR,prod(dims),J,J);
vectors=[]; fro=[]; mx=[]; weights=[];
for ir=1:prod(dims)
    rr=R(ir,:); expanded=rr;
    for d=1:3
        if mod(dims(d),2)==0 && rr(d)==-dims(d)/2
            other=expanded; other(:,d)=-rr(d); expanded=[expanded;other]; %#ok<AGROW>
        end
    end
    count=size(expanded,1); block=reshape(H(ir,:,:),J,J)/count;
    vectors=[vectors;expanded]; %#ok<AGROW>
    fro=[fro;repmat(norm(block,'fro'),count,1)]; %#ok<AGROW>
    mx=[mx;repmat(max(abs(block(:))),count,1)]; %#ok<AGROW>
    weights=[weights;repmat(1/count,count,1)]; %#ok<AGROW>
end
distance=sqrt(sum((vectors*cell_bohr*0.529177210903).^2,2));
tab=table(vectors(:,1),vectors(:,2),vectors(:,3),distance,weights,fro,mx, ...
    'VariableNames',{'R1','R2','R3','distance_A','boundary_weight','frobenius_eV','max_element_eV'});
tab=sortrows(tab,'distance_A');
end
function r=center(N)
r=0:N-1; r(r>=N/2)=r(r>=N/2)-N;
end
