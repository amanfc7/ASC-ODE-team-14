// Exercise 21.8: mechanical systems
//
// One executable (task21) for all parts of Exercise 21.8:
//   21.8.1 c)     exact derivative of MSS_Function vs numerical derivative
//   21.8.1 b), d) distance constraints: double pendulum, chain, spinning top, crane
//   21.8.2 e)     pendulum energy over 1000 periods: Euler, implicit Euler,
//                 Crank-Nicolson, Stoermer-Verlet
//   21.8.2 f)     Stoermer-Verlet for a chain: largest stable time step
//   21.8.2 g)     pendulum as DAE with the generalized-alpha method
// (21.8.1 a), the examples of the mechsystem directory, are the targets test_mass_spring
//  and the Python module mass_spring.)

void runJacobianCheck();    // src/21.8.1_jacobian_check.cpp
void runStructures();       // src/21.8.1_structures.cpp
void runPendulumEnergy();   // src/21.8.2_pendulum_energy.cpp
void runVerletChain();      // src/21.8.2_verlet_chain.cpp
void runPendulumDAE();      // src/21.8.2_pendulum_dae.cpp

int main()
{
  runJacobianCheck();
  runStructures();
  runPendulumEnergy();
  runVerletChain();
  runPendulumDAE();
}
