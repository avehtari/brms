  /* compute monotonic splines
   * Args:
   *   scale: a simplex parameter
   *   x: basis functions of the spline at one value
   * Returns:
   *   a scalar between 0 and the number of knot intervals
   */
  real mo(vector scale, row_vector x) {
    return rows(scale) * dot_product(scale, x);
  }
