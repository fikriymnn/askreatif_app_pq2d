// Tambahkan di atas class SolverPage
class UnifacDecomposed {
  final String name;
  final double moleFraction;
  final double lnGammaC; // Kombinatorial
  final double lnGammaR; // Residual
  final double lnGamma; // Total = lnGammaC + lnGammaR
  final double gamma; // exp(lnGamma)

  const UnifacDecomposed({
    required this.name,
    required this.moleFraction,
    required this.lnGammaC,
    required this.lnGammaR,
    required this.lnGamma,
    required this.gamma,
  });
}
