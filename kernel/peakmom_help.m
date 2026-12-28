% PEAKMOM  Galerkin moments of flat and curved triangles: r = peakmom(command, ...)
%
%   v = peakmom('version')                                         [major minor patch]
%   r = peakmom('pair',    vt, vs, k, ops, order, fam, p, nbf, tabt, tabs)
%   r = peakmom('points',  vs, k, x, p, order)
%   r = peakmom('pw',      v,  k, d, p, order)
%   r = peakmom('cpair',   xt, xs, k, ops, order, fam, p, nbf, tabt, tabs)
%   r = peakmom('cpoints', xs, k, x, order, fam, p, nbf, tab)
%   r = peakmom('cpw',     x6, k, d, order, fam, p, nbf, tab, rot)
%
% Results, struct r (M = (p + 1)(p + 2)/2 shapes, n columns of x or d):
%   pair, cpair   L, nL, K, nK, i4K, i4nK (nbf_t, nbf_s); [] if ops does not want it
%   points        S, Sp (M, n), gradS (3, M, n)
%   pw            P (M, n)
%   cpoints       A, gradPhi, C (3, nbf, n), Phi (nbf, n)
%   cpw           P (3, nbf, n)
%
% Arguments; from ops, p or order on they are optional, [] takes the default:
%   vt, vs, v     triangle (3, 3), one vertex per column
%   xt, xs, x6    curved triangle (3, 6): vertices, then mid nodes of the edges (2,3), (3,1), (1,2)
%   k             wavenumber, real or complex, 1/(unit of the coordinates)
%   x, d          points (3, n), curved source: off the surface; unit directions (3, n)
%   ops           sum of 1 L, 2 nL, 4 K, 8 nK (1)
%   order         0 default orders, -1 fast preset, n > 0 forced (0)
%   fam           1 RWG, 2 n x RWG, 0 tables of f, 3 tables of f for n x f; pairs: [test source] (1)
%   p, nbf        degree 1 to 3 (1); functions per side, pairs: [test source] (3)
%   tabt, tabs    {fk, df, dnxf}: (3, M, nbf), (M, nbf), (M, nbf)
%   tab; cpair    {fh, dh}: (2, M, nbf), (M, nbf); fam 3: {fh}
%   rot           1: n x f in place of f (0)
%
% NOTE: p and order change places between points and cpoints.
% Errors: peakmom:argument (size or type), peakmom:status (handbook, table Status codes).

% build_mex copies this file to peakmom.m beside peakmom.mex*, which runs in its place.
function varargout = peakmom(varargin)
  error('peakmom:load', 'no gateway peakmom.mex* on the path: run build_mex');
end
