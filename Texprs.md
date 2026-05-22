The Texprs subdirectory is responsible for writing expression templates of time derivatives of any order. 
```cpp
using namespace fornfdm; 
texprs::NthTimeDeriv<1> Ut; 
texprs::NthTimeDeriv<2> Utt;
auto sum = Ut + Utt; 
auto mult = 5.0 * Utt; 
```

Since these are expression in time, there is no fixed getter method to evaluate them. The Texprs subdirectory solves this by using the `Executor` class to wrap an expression by reference. This executor manages 2 fifo queues. One of N solution vectors, and one of N+1 time values. 
```cpp
using namespace fornfdm; 
texprs::NthTimeDeriv<1> Ut; 
texprs::Executor exec(Ut); // holds reference. 

std::cout << "numStoredSols: " << exec.numStoredSols << std::endl;  
std::cout << "numStoredTimes: " << exec.numStoredTimes << std::endl; 

// configured to use more times than the minimum needed for 1st derivatve (2 previous solution)
auto exec02 = texprs::make_Executor<4>(Ut); 
std::cout << "numStoredSols: " << exec02.numStoredSols << std::endl;  
std::cout << "numStoredTimes: " << exec02.numStoredTimes << std::endl; 

// times can be pushed iterators 
fornfdm::Vector times = fornfdm::linspaced(5,0.0,4.0);

// it contains 1 past the end of untouched range. 
auto it = exec.pushTimeRange(times.cbegin(), times.cend()); 
std::vector untouched(times.cbegin(), it); 

std::cout << "times pushed: " << times.transpose() << std::endl;
utils::print_vec(untouched, "unused times");   
utils::print_vec(exec.getStoredTimes(), "unused times");   

// or pushed 1 at a time. 
exec.pushTime(5.0); 
utils::print_vec(exec.getStoredTimes(), "unused times");   

// Solutions have iterator and single entry analogs
std::vector<fornfdm::Vector> sols = { fornfdm::linspaced(11,0,10), fornfdm::linspaced(11,11,21) }; 

// returns one past the end of unused solutions
auto sol_it = exec.pushSolutionRange(sols.cbegin(), sols.cend()); 

std::cout << "stored sol: " << exec.getStoredSolutions()[0].transpose() << std::endl;

exec.pushSolution(sols[0]); 
std::cout << "stored sol: " << exec.getStoredSolutions()[0].transpose() << std::endl; 


// Also for convenience
exec.getExpiringSolution(); // == exec.getStoredSolutions()[0]
exec.getCurrentSolution(); // == exec.getStoredSolutions()[exec.numStoredSols - 1]
exec.rotateStoredSolutions(1); // std::rotate(sols.begin(), sols.begin() + n, sols.end()) 

```

the big 3 used in building finite difference equations from Eigen expression are Executor::calculate, Executor::getInvCoeff, and Executor::getRhsExpression. calculate must be called to update the internals of the Executor first. getInvCoeff will return either a fornfdm::Scalar, or a fornfdm::DiagMatrix. getRhsExpression returns a non trivial Eigen expression that shouldn't be evaluated immediately if possible.  
```cpp
using namespace fornfdm; 
texprs::NthTimeDeriv<1> Ut; 
texprs::Executor exec(Ut); // holds reference. 

exec.pushTime(0.0); 
exec.pushTime(1.0); 

fornfdm::Vector v = fornfdm::linspaced(11,0,10); 
exec.pushSolution(v); 

exec.calculate(1.0); // calculate finite difference weights for nodes [0,1] at x_bar = 1 

// internals hold [0, 1, -1, 1] in m_weights_arr; 
// Ut = D(U) is discretized as 
// -1 U(0.0) + 1 U(1.0) = D(U) 
// rearranging... 
// U(1.0) = D(U) + U(0.0) 

// confirming executor is working...
fornfdm::Vector rhs = exec.getRhsExpression(); 
std::cout << "built rhs: " << rhs.transpose() << std::endl; 
std::cout << "inverse coeff: " << exec.getInvCoeff() << std::endl;

// example with more stored solutions 
texprs::NthTimeDeriv<2> Utt; 
texprs::Executor exec02(Utt); 
std::cout << "n sols: " << exec02.numStoredSols << " n+1 times: " << exec02.numStoredTimes << std::endl; 

exec02.pushTime(0.0);
exec02.pushTime(1.0);
exec02.pushTime(2.0);

exec02.pushSolution(v); 
exec02.pushSolution(v); 

exec02.calculate(2.0); 

// internals hold [0, 0, 1, -0.5, 0, 0.5, 1, -2, 1]
// Utt = D(U) discretized as 
// -1 U(0.0) + 2 U(1.0) + 1 U(2.0) = D(U) 
// rearranging...
// U(2.0) = c * D(U) + c * [-2 U(1.0) + 1 U(0.0)]
// here c is the "inverse coeff" 1/(1) that originally 
// multiplied the most recent solution

std::cout << "by hand: " << (-1.0 * (-2.0 * v + v)).transpose() << std::endl; 

fornfdm::Vector rhs02 = exec02.getRhsExpression().eval(); 
std::cout << "executor: " << exec02.getRhsExpression().eval().transpose() << std::endl; 
cout << "inverse coeff: " << exec02.getInvCoeff() << std::endl; 
```