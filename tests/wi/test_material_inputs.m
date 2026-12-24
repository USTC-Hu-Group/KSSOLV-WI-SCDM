function test_material_inputs
% Guard against incomplete uploads and legacy spin-doubled channel counts.
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
energy = fullfile(root,'src','SCF_DCM','Energy');
for name = {'getEharmonic','getEion','getEntropy','getExc','getExx','getExxgkk'}
    expected = fullfile(energy,[name{1} '.m']);
    assert(strcmp(which(name{1}),expected), 'Missing or shadowed %s', expected);
end
entropy = getEntropy([-1;0;1],0,1,'gauss');
assert(abs(entropy + (1+2*exp(-1))/(2*sqrt(pi))) < 1e-12);
mol = struct('nspin',1,'noncolin',false,'vol',2,'n1',2,'n2',1,'n3',1);
assert(abs(getExc(mol,[1;2],[3;4],[0;4]) - 10) < 1e-12);

spec = jsondecode(fileread(fullfile(root,'example','wi','soc_aumn','case_metadata.json')));
assert(spec.estimated_num_wann_from_pao == 40 && spec.nbnd_nscf == 90);
crystal.atoms = struct('symbol',{'Mn','Au'});
crystal.alist = [1;2];
crystal.xyzlist = [0.5 0.5 0.5;0 0 0];
crystal.funct = 'PBE';
crystal.nspin = 4;
crystal.lspinorb = true;
kssolvpptype('default');
[~,info] = compute_pao_projectability(crystal,spec.nbnd_nscf,1,true);
assert(info.total_count == spec.estimated_num_wann_from_pao);
for i = 1:numel(info.species)
    channels = info.channel_quantum_numbers{i};
    expected = spec.pseudopotentials.(info.species{i}).coupled_spinor_pao;
    assert(expected == 20 && sum(2*channels(:,3)+1) == expected);
end
fprintf('PASS: bundled SCF energy functions and AuMn coupled PAOs (20 + 20).\n');
end
