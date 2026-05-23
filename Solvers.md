The Solvers subdirectory implements finite difference schemes through time. The SolverBase interfaces accepts a templated SolverArgs struct consisting of a `shared_ptr` to a const of non const `fornfdm::Mesh`, a `shared_ptr` to any container of real valued times, and a `std::vector` of `fornfdm::Vectors` for the initial condition.

```cpp
// Building a SolverArgs 
using namespace fornfdm; 

// 30 uniform steps 0 to pi. 1 dimension
auto m = fornfdm::make_Mesh(fornfdm::linspaced(30,0.0,3.14159),1); 

// Eigen's linspaced doubles. ensuring t is a shared_ptr to container of real numbers
auto t = std::make_shared<const Eigen::VectorXd>(Eigen::VectorXd::LinSpaced(50,0.0,1.0)); 

// std::vector of solutions determing initial conditions
std::vector<fornfdm::Vector> ics; 
auto lam = [](double x){ return std::sin(x); }; 
ics.push_back(fornfdm::make_Discretization(m, lam)); 

solvers::SolverArgs args{std::move(m), std::move(t), std::move(ics)}; 
```

It also accepts a `SavePolicy` that defines saveSolution(fornfdm::Vector) and saveLastSolution(fornfdm::Vector). 
There are already multiple different functionalities inside of SavePolicies.hpp. 
```cpp
struct EmptySaver
{
  void saveSolution(const fornfdm::Vector& sol){}; 
  void saveLastSolution(const fornfdm::Vector& sol){}; 
};

// passed together with SolverArgs to .calculate() 
my_solver.calculate(args, EmptySaver{})
```

Any solver will need to mediate between a Texprs expression, Diffops expression, and OutsideSteps tuple. 
the following example constructs the ExplicitSolver. 
```cpp
using namespace fornfdm;
linops::NthPartialDeriv<1,0> Ux; 
texprs::NthTimeDeriv<1> Ut; 
osteps::BCPair bcs(osteps::DirichletBC(0.0),osteps::DirichletBC(0.0)); 

// Wraps linops, texprs, osteps by reference. 
solvers::ExplicitSolver my_solver(Ut,Ux,std::tie(bcs)); 

// calling calculate and printing every timestep. 
my_solver.calculate(args, PrintSaver{}); 
```

Also contained in the Solvers subdirectory is the `Interpolator` class +  `interpolate()` free function. 
Solvers and SolverArgs can be wrapped together by the Interpolator class to evaluate any point in time with a `fornfdm::Coordinate`.
Whatever SolverArgs is passed will have its `shared_ptr<M>` converted to `shared_ptr<const fornfdm::Mesh>` to ensure interpolation uses the same domain at any point in time. 

```cpp
using namespace fornfdm;
linops::NthPartialDeriv<2,0> Uxx; 
texprs::NthTimeDeriv<1> Ut; 
osteps::BCPair bcs(osteps::DirichletBC(0.0),osteps::DirichletBC(0.0)); 

// ImplicitSolver is more stable over repeated steps
solvers::ImplicitSolver my_solver(Ut,Uxx,std::tie(bcs)); 

solvers::SolverArgs args{
  std::make_shared<const fornfdm::Mesh>(fornfdm::linspaced(30,0.0,3.14159)),
  std::make_shared<const Eigen::VectorXd>(Eigen::VectorXd::LinSpaced(100,0.0,1.0))
}; 
args.initialConditions = {fornfdm::make_Discretization(args.mesh, [](double x){return std::sin(x); })}; 

// All solvers are non-copyable (interpolator is as well) 
solvers::Interpolator interp(std::move(my_solver), args); 


// Diffusiong has an exact solution for sin(x) initial condition
double t = 0.5; 
double x = 3.14159 / 4; 
std::cout << "exact: " << std::sin(x) * std::exp(-t) << std::endl;
std::cout << "interp: " << interp.solAt<1>(t, {x}) << std::endl; 
// exact: 0.428882
// interp: 0.429691
```


