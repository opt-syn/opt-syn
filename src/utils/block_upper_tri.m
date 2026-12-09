function M = block_upper_tri(A, B, C)
%block_upper_tri form the block-upper-triangular [A, B; 0, C].

assert(size(A,1) == size(B,1), 'A and B must have the same number of rows.');
assert(size(B,2) == size(C,2), 'B and C must have the same number of columns.');

M = [A, B;
    zeros(size(C,1), size(A,2)), C];
end