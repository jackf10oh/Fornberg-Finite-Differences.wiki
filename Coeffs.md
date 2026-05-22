The Coeffs subdirectory implements a custom Eigen expression for diagonal matrices. AutonomousCoeff and TimeDepCoeff but conform the Diffops interface, accepting times and meshes. They can left multiply both Diffops expressions and Texprs expressions. 

```cpp
using namespace fornfdm; 
std::shared_ptr<const fornfdm::Mesh> m = fornfdm::make_Mesh(fornfdm::linspaced(11,0.0,10.0),1); 

linops::NthPartialDeriv<1,0> Ux; 
Ux.setMesh(m); 
std::cout << Ux << std::endl; 

linops::AutonomousCoeff c01 = [](double x){ return x*x; }; 
c01.setMesh(m); 
std::cout << c01.toDenseMatrix() << std::endl; 

// function signature for time dependent coeffs always use 1st argument for time. 
linops::TimeDepCoeff c02 = [](double t, double x){ return t + x*x; }; 
c02.setMesh(m);
c02.setTime(10.0);  // time depend operators need setMesh() AND setTime()
std::cout << c02.toDenseMatrix() << std::endl; 

// coefficients operator* results in Diffops expressions.

auto mult_Ux = c01 * Ux; 
// std::cout << mult_Ux << std::endl; // currently an empty matrix. need setMesh() before behaving as a matrix
mult_Ux.setMesh(m); 
std::cout << mult_Ux << std::endl;

// time dependency propagates through exrpession trees 
auto mult_Ux_tiemdep = c02 * Ux; 
mult_Ux_tiemdep.setMesh(m);
mult_Ux_tiemdep.setTime(10.0);  
std::cout << mult_Ux_tiemdep << std::endl;

// Eigen's operators (+,-,*) can build the rest of an expression tree 
// with different time dependencies. 
auto good_xpr = mult_Ux + mult_Ux_tiemdep; 
good_xpr.setMesh(m); good_xpr.setTime(10.0); 
std::cout << good_xpr << std::endl; 

// but as in Diffops examples. 
// this is a fast way to make dangling references 
auto bad_xpr = c01 * Ux + c02 * Ux;
// bad_xpr.setMesh(m);  // seg fault :-( 
```