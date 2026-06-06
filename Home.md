Welcome to the Fornberg-Finite-Differences wiki!
This wiki is broken up into individual pages for each subdirectory and how the work. All subdirectories will make use of utilities.
There are 2 classes that are in the basic fornfdm directory. `Mesh` and `Coordinate`. Below are a codes blocks demonstrating each.

```cpp
// Mesh class ----------------------------------
using namespace fornfdm; 

// meshes are passed to fornfdm classes by shared_ptr

// 1 dimensionsal mesh 
std::shared_ptr<fornfdm::Mesh> mesh_01 = fornfdm::make_Mesh(1); 

// 2 dimensional mesh
auto mesh_02 = fornfdm::make_Mesh(2);

// 2 axes with copies of the same value on construction
auto mesh_03 = fornfdm::make_Mesh(fornfdm::linspaced(11,0.0,10.0), 2); 

// 3 axes each with different initials 
auto mesh_04 = make_Mesh(linspaced(11,0.0,10.0), linspaced(21, 0.0, 20.0), linspaced(101,-10.0,10.0)); 

// getters 
std::cout << "# of dims: " << mesh_04->numDims() << std::endl; 
std::cout << "axis 0: " << mesh_04->getAxis(0).transpose() << std::endl;
std::cout << "axis 0 size: " << mesh_04->sizeOfDim(0) << std::endl;
std::cout << "axis 1: " << mesh_04->getAxis(1).transpose() << std::endl;
std::cout << "axis 1 size: " << mesh_04->sizeOfDim(1) << std::endl;
std::cout << "axis 1: " << mesh_04->getAxis(1).transpose() << std::endl;
std::cout << "axis 1 size: " << mesh_04->sizeOfDim(1) << std::endl;

// utilities 
std::cout << "full sizes product: " << mesh_04->sizesProduct() << std::endl; 
std::cout << "middle product [0,2]: " << mesh_04->sizesMiddleProduct(0,2) << std::endl; 

// swappable. (asserts # of dimensions are equal)
mesh_02->swap(*mesh_03); 

// Coordinate class -----------------------------
fornfdm::Coordinate<3> c1{0.0, 1.0, 2.0}; 
std::cout << c1 << std::endl;

// access through .values
c1.values[0] = 4.0; 
std::cout << c1 << std::endl;

// .apply() accepts callable types with fixed arity <= values.size()
using fornfdm::Scalar;
auto sum = [](Scalar x, Scalar y, Scalar z){ return x+y+z; }; 
std::cout << c1.apply(sum) << std::endl;

// constructors also take Mesh + flattened idx
std::shared_ptr<fornfdm::Mesh> mesh = fornfdm::make_Mesh(fornfdm::linspaced(5,0.0,4.0),2); 
fornfdm::Coordinate<2> c2(mesh.get(), 100);
std::cout << c2 << std::endl; 

/* free function to map a fornfdm::Mesh to values func(x) through callable type 
template<class Callable>
auto discretize(std::shared_ptr<const fornfdm::Mesh> mesh, const Callable& func)
{
  std::size_t s = mesh->sizesProduct(); 
  constexpr std::size_t N = fornfdm::internal::callable_traits<Callable>::arity; 
  auto lam = [func, m = std::move(mesh)](std::size_t i){ return fornfdm::Coordinate<N>(m.get(), i).apply(func); }; 
  return Eigen::CwiseNullaryOp<decltype(lam), fornfdm::Vector>(s, 1, std::move(lam)); 
} 
*/

std::cout << discretize(mesh, [](Scalar x, Scalar y){ return x*x + y*y; }) << std::endl;

```

Lastly is a basic example solving the Diffusion equation. As a glance into other subdirectories of fornfdm.
```cpp
using namespace fornfdm; 

constexpr double pi = 3.14159265385; 

// Domain + Times
solvers::SolverArgs args{
  .mesh = make_Mesh(fornfdm::linspaced(20,0.0,pi), 1), 
  .times = std::make_shared<const fornfdm::Vector>(fornfdm::linspaced(100,0.0,0.5))
}; 

// Initial Conditions  
auto v = fornfdm::make_Discretization(args.mesh, [](double x){ return std::sin(x); }); 
args.initialConditions = { std::move(v) };

// LHS in time using texprs
auto Ut = texprs::NthTimeDeriv<1>{}; 

// RHS in space using linops
auto Uxx = linops::NthPartialDeriv<2,0,fornfdm::linops::Centered<5>>{}; 

// Boundary Conditions using outside_steps
auto left = osteps::Dirichlet(0.0); 
auto right = left;
osteps::BCPair bcs(left,right); 

// Solving using solvers 
solvers::ExplicitSolver my_solver(Ut,Uxx,std::tie(bcs)); 

// 1D Print with utilities
auto sol = my_solver.calculate(args, solvers::LastSaver{}); 
utils::print_vec(args.initialConditions[0],"Initial"); 
utils::print_vec(sol, "Sol"); 
```