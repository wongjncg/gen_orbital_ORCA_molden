function[V] = gen_dens(rdm1_AO, AO_info, basis, coordfile, grid, orbitaltype, threshold, diag_flag)

%{
Given the density matrix in atomic orbital basis (for both rows and columns),
construct the density as sum_{i,j} psi(i)*psi(j)*tdm1(i,j) onto a 3D grid
where psi is the atomic orbital.

To accelerate the calculation, define the threshold value for matrix elements such that
only abs(tdm1(i,j)) >= threshold terms are included.

Note: Before using gen_dens.m, please check the norm of MO GTO basis is close to 1 using gen_MO.m

If diag_flag = 1, then compute only the i = j terms.
WARNING: Do not enable this when plotting transition densities!
%}

% Load coordinate file
if ischar(coordfile) == 1
  coord = importdata(coordfile);
else
  coord = coordfile;
end

% AO info array
ind  = AO_info.pos_ind; % Atomic position index
l    = AO_info.l;       % Orbital angular momentum
m    = AO_info.m;       % Magnetic quantum number
if any(strcmpi(orbitaltype, {'Gaussian','GTO','G'}))
  cG = AO_info.cG;     % Gaussian contraction index
end

if any(strcmpi(orbitaltype, {'Slater','STO','S'}))
  error('Not implemented for density calculation!')
end

% Initialize output based on input 3D grid size
V = zeros(size(grid.X));
% Atomic index counter (to reduce number of 3D grid computation)
counter   = 0;
counter2  = 0;
% Index counter to track when index i in tdm1(i,j) is different from that in tdm(i,i)
counter_i = 0;

% Compute psi(i)*psi(j)*tdm1(i,j)
for i = 1:length(ind)
  % Generate diagonal term
  if abs(rdm1_AO(i,i)) >= threshold
    % Update counter and grid if atom index changes
    if counter ~= ind(i)
      counter = ind(i);
      pos.X = grid.X - coord(counter, 3);
      pos.Y = grid.Y - coord(counter, 4);
      pos.Z = grid.Z - coord(counter, 5);
    end
    % Compute radial component based on basis type
    if any(strcmpi(orbitaltype, {'Gaussian', 'GTO', 'G'}))
      % Set which contracted Gaussian file to read
      cG_file = strcat('cGaussian', num2str(cG(i)));
      elem = get_elementsymbol(coord(ind(i), 2)); % Atomic species
      cp = basis.(elem).(cG_file).cp;
      alpha = basis.(elem).(cG_file).alpha;
      % Sum contracted Gaussian over primitives
      Rl = GTOcontracted(l(i), pos.X, pos.Y, pos.Z, cp, alpha);
    elseif any(strcmpi(orbitaltype, {'Slater','STO','S'}))
      disp('Not implemented yet for STO!')
      return
    end
    % Compute unnormalized real angular component
    Ylm = SphericalHarmonics(l(i), m(i), pos.X, pos.Y, pos.Z, 0);
    norm_AO = sum(abs(Rl.*Ylm).^2, 'all')*grid.dV;
    icomp = Rl.*Ylm/sqrt(norm_AO);
    counter_i = i;
    % Map psi(i)*psi(i)*tdm1(i,i) onto 3D grid
    V = V + rdm1_AO(i,i)*icomp.*icomp;
  end

  % Generate off-diagonal term
  for j = 1:length(ind)
    % Generate for index j != i
    if j ~= i && diag_flag == 0 && abs(rdm1_AO(i,j)) >= threshold
      % Generate index i and counter if different
      if i ~= counter_i
        % Update counter and grid if atom index changes
        if counter ~= ind(i)
          counter = ind(i);
          pos.X = grid.X - coord(counter, 3);
          pos.Y = grid.Y - coord(counter, 4);
          pos.Z = grid.Z - coord(counter, 5);
        end
        % Compute radial component based on basis type
        if any(strcmpi(orbitaltype, {'Gaussian', 'GTO', 'G'}))
          % Set which contracted Gaussian file to read
          cG_file = strcat('cGaussian', num2str(cG(i)));
          elem = get_elementsymbol(coord(ind(i), 2)); % Atomic species
          cp = basis.(elem).(cG_file).cp;
          alpha = basis.(elem).(cG_file).alpha;
          % Sum contracted Gaussian over primitives
          Rl = GTOcontracted(l(i), pos.X, pos.Y, pos.Z, cp, alpha);
        elseif any(strcmpi(orbitaltype, {'Slater','STO','S'}))
          disp('Not implemented yet for STO!')
          return
        end
        % Compute unnormalized real angular component
        Ylm = SphericalHarmonics(l(i), m(i), pos.X, pos.Y, pos.Z, 0);
        norm_AO = sum(abs(Rl.*Ylm).^2, 'all')*grid.dV;
        icomp = Rl.*Ylm/sqrt(norm_AO);
        counter_i = i;
      end

      % Generate for index j
      % Update counter and grid if atom index changes
      if counter2 ~= ind(j)
        counter2 = ind(j);
        pos2.X = grid.X - coord(counter2, 3);
        pos2.Y = grid.Y - coord(counter2, 4);
        pos2.Z = grid.Z - coord(counter2, 5);
      end
      % Compute radial component based on basis type
      if any(strcmpi(orbitaltype, {'Gaussian', 'GTO', 'G'}))
        % Set which contracted Gaussian file to read
        cG_file = strcat('cGaussian', num2str(cG(j)));
        elem = get_elementsymbol(coord(ind(j), 2)); % Atomic species
        cp = basis.(elem).(cG_file).cp;
        alpha = basis.(elem).(cG_file).alpha;
        % Sum contracted Gaussian over primitives
        Rl = GTOcontracted(l(j), pos2.X, pos2.Y, pos2.Z, cp, alpha);
      elseif any(strcmpi(orbitaltype, {'Slater','STO','S'}))
        disp('Not implemented yet for STO!')
        return
      end
      % Compute unnormalized real angular component
      Ylm = SphericalHarmonics(l(j), m(j), pos2.X, pos2.Y, pos2.Z, 0);
      norm_AO = sum(abs(Rl.*Ylm).^2, 'all')*grid.dV;
      jcomp = Rl.*Ylm/sqrt(norm_AO);
      % Map psi(i)*psi(j)*tdm1(i,j) onto 3D grid
      V = V + rdm1_AO(i,j)*icomp.*jcomp;
    end
  end
end
