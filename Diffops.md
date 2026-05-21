The Diffops subdirectory is responsible for writing expression templates involving partial derivatives. The EigenFdmPlugin.hpp header file is added to Eigen::SparseMatrixBase to define the interface all Diffops + Eigen expressions conform to. It includes setMesh(), getMesh(), setTime(), and getTime(). 

Inside of Diffops expression templates, SFINAE disables operators between different directions or different time dependency. this is determined in fornfdm::linops::internal::traits<T>. 

Since all Diffops expression are marked "NestByRefBit" inside their Eigen traits, this poses a problem. Expressions of different directions or time dependency must use Lvalues to avoid dangling references. 

EXAMPLE! 

A second issue arises from Diffops operators. If an expression has has setMesh() called, it _almost_ acts like an Eigen lib matrix. Assuming "expr" is a variable resulting from a Diffops expr: `3*expr` will not behave like 3 times the Eigen lib's matrix. it creates a new Diffop expression that will behave like Eigen lib matrices **after** it has setMesh() called a 2nd time. to get around this all classes derived from PartialDerivBase have a toEigen() method to static cast to Eigen lib's classes by reference. This bypasses the constructions of `3*expr` as a Diffops expression and instead behave like a full, complete Eigen lib matrix