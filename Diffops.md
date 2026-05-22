The Diffops subdirectory is responsible for writing expression templates involving partial derivatives. The EigenFdmPlugin.hpp header file is added to Eigen::SparseMatrixBase to define the interface all Diffops + Eigen expressions conform to. It includes setMesh(), getMesh(), setTime(), and getTime().

The core class used in constructing finite difference stencils is `fornfdm::linops::NthPartialDeriv`. It accepts 3 template parameters, the order of the derivative, the direction of the derivative, and a "node selector" type argument responsible for determining the finite difference scheme. i.e. centered,forward, or backward and how many nodes minimum. The 3rd template parameter is defaulted to use a centered scheme with minimal nodes. 

```cpp
using namespace fornfdm; 
// fornfdm C++ classes and their familiar mathematical notation. 
linops::NthPartialDeriv<1,0> Ux;
linops::NthPartialDeriv<2,0> Uxx;
linops::NthPartialDeriv<3,0> Uxx;
linops::NthPartialDeriv<1,1> Uy;
linops::NthPartialDeriv<2,1> Uyy; 
linops::NthPartialDeriv<3,1> Uyyy; 

// using the 3rd parameter for different schemes, minimum nodes 
linops::NthPartialDeriv<1,0,linops::Centered> Ux_centered; // the default template parameter 
linops::NthPartialDeriv<1,0,linops::Forward> Ux_forward; // uses forward / one sided finite difference weights 
linops::NthPartialDeriv<1,0,linops::Centered<4>> Ux_centered4; // uses 4 nodes in finite difference weights, despite 1st derivate only requiring 2
``` 

Inside of Diffops expression templates, SFINAE disables operators between different directions or different time dependency. this is determined in fornfdm::linops::internal::traits<T>. 

Since all Diffops expression are marked "NestByRefBit" inside their Eigen traits, this poses a problem. Expressions of different directions or time dependency must use Lvalues to avoid dangling references. 

```cpp
using namespace fornfdm; 

// same direction, node selectors, and neither is time dependent -> Diffops operators(+,-,*) are used 
// resulting in linops::NwiseBinaryOp<...>
auto xpr_good = linops::NthPartialDeriv<1,0>{} + linops::NthPartialDeriv<2,0>{};

// different directions -> Eigen expression 
auto xpr_bad_01 = linops::NthPartialDeriv<1,0>{} + linops::NthPartialDeriv<1,1>{};

// different node selectors -> Eigen expression
auto xpr_bad_02= linops::NthPartialDeriv<1,0,linops::Centered>{} + linops::NthPartialDeriv<2,0,linops::Forward>{};

// In both of these cases, the Eigen expression is formed and immediately has dangling references to expired Rvalues. 
```

A second issue arises from Diffops expressions. If an expression has has setMesh() called, it _almost_ acts like an Eigen lib matrix. FornFdm gives a tpye allise `fornfdm::CSRMatrix` for `Eigen::SparseMatrix<fornfdm::Scalar, Eigen::RowMajor>`

```cpp
using namespace fornfdm;
auto m = fornfdm::make_Mesh(fornfdm::linspaced(11,0.0,10.0),1); // 1 dimensional mesh. 11 uniform steps from 0.0 to 10.0 
linops::NthPartialDeriv<1,0> Ux; 
Ux.setMesh(m); // Diffops evaluators calculates the finite difference stencil. 

fornfdm::CSRMatrix good_copy = Ux; // The template specialization of Eigen::internal::evaluator writes Ux into a proper Eigen matrix 
std::cout << good_copy << std::endl; 

// !!! Diffops expression "block" expression from evaluating. 

forfdm::CSRMatrix bad_eval = 3.0 * Ux; // 3.0 * Ux results in a fornfdm::linops::NwiseUnaryOp that hasn't had setMesh() called yet
std::cout << bad_eval << std::endl; // no matrix present :-(

fornfdm::CSRMatrix good_eval = 3.0 * Ux.toEigen(); // toEigen() static casts to an Eigen derived type and allows expression to evaluate. 
std::cout << good_eval << std::endl; // eval results in full matrix
``` 