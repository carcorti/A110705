default(parisizemax, "8G");

P(n) = 1 + 42 * (100^(n+1) - 1) / 99;

n = 42158;
N = P(n);

print("field\tvalue");
print("n\t", n);
print("digits\t", #Str(N));
print("base3_fermat_prp\t", lift(Mod(3, N)^(N-1)) == 1);
print("pari_ispseudoprime\t", ispseudoprime(N));
