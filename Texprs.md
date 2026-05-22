The Texprs subdirectory is responsible for writing expression templates of time derivatives of any order. 
```cpp
using namespace fornfdm; 
texprs::NthTimeDeriv<1> Ut; 
texprs::NthTimeDeriv<2> Utt;
auto sum = Ut + Utt; 
auto mult = 5.0 * Utt; 
```

Since these are expression in time, there is no fixed getter method to evaluate them. The Texprs subdirectory solves this by using the `Executor` class to wrap an expression by reference. This executor manages 2 fifo queues. 1 of N solution vectors, and one of N+1 time values. 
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

It also includes an Executor class that is responsible for managing fifo queues of time values + solution vectors. The Executor performs calculations according to the wrapped expression. Texprs also makes use of the Coeffs subdirectory by allowing multiplications of the form: EXAMPLE