# Four-spin low-temperature model

Exploratory synthetic model, not peer reviewed. ATG is not used. Four Fe spins S=5/2, exact 1296-dimensional spectrum. Band labels use the isotropic exchange parent and energy ordering, requiring further validation under mixing.

The lowest band fitted to C + D M² + B4 M⁴ has held-out errors 0.001661 K (quadratic) and 0.0000401 K (quartic). At 0.5 T and 2 K, magnetization is 6.857540 μB for the full model, 7.043036 μB for the single-band quartic model, and 6.857888 μB for three bands. This is one synthetic example, not an established general result. The exact spectrum and reproducibility scripts are retained locally in v21_audit/lowfit_01.

Fit results:

```csv
band,spin,degree,C,D,B4,test_m,max_test_error_K
0,5,2,-442.26953973316364,-0.10766971296921297,0,[1 2 3 4],0.0016606704045898368
0,5,4,-442.26953973316387,-0.10796094044869542,1.1649099179552556e-05,[1 3 4],4.004410681091031e-05
1,4,2,-438.5881743182589,-0.11965585398491234,0,[1 2 3],0.002301294136202614
1,4,4,-438.5881743182595,-0.12024831090109929,3.702855726118529e-05,[1 3],3.150497195747448e-05
2,4,2,-433.536740791525,-0.11848468487861588,0,[1 2 3],0.002204772500249419
2,4,4,-433.53674079152535,-0.11905183984843969,3.544718561355448e-05,[1 3],2.840019379846126e-05


```
