\\ Verify Chapter 7 using exact number-field and cyclotomic arithmetic.

ell = 163;
if(!isprime(ell) || valuation(ell-1, 3) != 4, error("incorrect residue field at 163"));
if((ell-1)/81 != 2 || lift(Mod(1/2, 9)) != 5, error("incorrect Tate pairing"));
N = ell^2;
P = x^82+(N-1)*x^81+(3*N-ell)*x+ell+3*N;
pi = Mod(x, x^81-ell);
pi_valuation(a) = vecmin(vector(81, j, my(c = polcoef(lift(a), j-1)); if(c, 81*valuation(c, ell)+j-1, +oo)));
if(pi_valuation(subst(P, x, pi)) != 162 || pi_valuation(subst(P', x, pi)) != 80, error("incorrect Hensel valuations"));
print("Prime 163: Tate pairing 5 modulo 9, Hensel valuations [162, 80]");

root9 = Mod(x, polcyclo(9));
verify_lens(m) = {
    my(value = sum(a=0, 8, root9^(m*a^2))/9,
        expected = if(m%3, 1/3, if(m%9, (1+2*root9^m)/3, 1)));
    if(value != expected, error("incorrect surgery value at ", m));
};
for(m=1, 9, verify_lens(m));
print("Lens values at m = 1, 3, 6, 9: [1/3, i/sqrt(3), -i/sqrt(3), 1]");

p = 433;
z_res = 198;
verify_place(d, phi_res, pi_expression, expected_u, slope) = {
    my(data = if(d == 0, [x^2+x+1, Mod(x,x^2+x+1), 0],
                 polcompositum(x^2+x+1, x^2-x-(d-1)/4, 1)[1]),
        b = bnfinit(data[1], 1), field = b.nf, places = idealprimedec(field, p),
        generator = pi_expression(data[2], data[3]), modulus, v, ratio);
    if(b.no != 1 || !bnfcertify(b), error("incorrect class number for d = ", d));
    if(norm(generator) != p, error("incorrect generator norm for d = ", d));
    for(i=1, #places,
        modulus = nfmodprinit(field, places[i]);
        if(places[i].f == 1 && lift(nfmodpr(field,data[2],modulus)) == z_res
          && (d == 0 || lift(nfmodpr(field,data[3],modulus)) == phi_res),
            v = places[i];
            break;
        );
    );
    if(v == 0 || idealval(field, generator, v) != 1, error("incorrect selected place"));
    ratio = nfmodpr(field, p/generator, modulus);
    if(lift(ratio) != expected_u || ratio^144 != z_res^slope, error("incorrect slope"));
    for(i=1, #b.fu,
        if(nfmodpr(field, b.fu[i], modulus)^144 != 1, error("noncube fundamental unit"))
    );
    if(nfmodpr(field, b.tu[2], modulus)^144 != 1, error("noncube torsion unit"));
    print("Prime 433, d = ", d, ": class number 1, unit cube tests passed, ratio ", expected_u, ", slope ", slope);
};
verify_place(0, 0, (z,ph)->13-11*z, 37, 0);
verify_place(33,159,(z,ph)->2-3*z+ph,232,1);
verify_place(41,167,(z,ph)->6+3*z-ph,200,2);

root3 = Mod(x, polcyclo(3));
B(a,b) = a[1]*b[2]-a[2]*b[1];
lines = [[1,0],[0,1],[1,1],[1,2]];
trace_numerator(indices) = {
    my(size = #indices, total = 0);
    forvec(coordinates=vector(size, i, [0,2]),
        my(vectors = vector(size, i, coordinates[i]*lines[indices[i]]));
        if(sum(i=1, size, vectors[i])%3==0,
            total += root3^lift(Mod(2*sum(i=1, size, sum(j=i+1, size, B(vectors[i],vectors[j]))),3));
        );
    );
    total;
};
triples = [[1,2,3],[1,3,4],[1,2,4],[2,3,4]];
for(i=1, 4, if(trace_numerator(triples[i]) != if(i < 3, -1, 1)*(1+2*root3), error("incorrect Maslov scalar")));
if(trace_numerator([1,2,3,4])/3 != -1, error("incorrect four-projector trace"));
print("Maslov scalars: [-i, -i, i, i], four-projector trace times 9: -1");
