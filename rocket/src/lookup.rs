//! Lookup tables read from CSV files, as quantities to interpolate with
//! [`retens::builtin::math::interpolation`].
//!
//! The files are in long form: a header, then one row per node of a rectangular grid, with a
//! column for the coordinate along each axis and one for each tabulated value, e.g.
//!
//! ```text
//! mach,alt_m,xcg_m,phi_deg,alpha_deg,CN,CM,...
//! 0.05,0,1.1,0,-30,-10.628,38.054,...
//! ```
//!
//! The axes of a grid are a tuple of [`axis`]es, each the column of the coordinates, their unit
//! and the number of nodes along it. [`CsvTable::table`] reads the values of a column at the
//! nodes into a [`LookupTable`], whatever the order of the rows:
//!
//! ```ignore
//! use retens::si::{angle::degree, length::meter, ratio::ratio};
//!
//! let csv = CsvTable::parse(include_str!("../data/static_derivatives.csv"));
//! let axes = (
//!     axis::<ratio, 20>("mach"),
//!     axis::<meter, 5>("alt_m"),
//!     axis::<meter, 6>("xcg_m"),
//!     axis::<degree, 19>("alpha_deg"),
//! );
//! let cna = csv.table::<ratio, _>(
//!     axes,
//!     "CNA_per_rad",
//!     InterpolationMethod::Linear,
//!     Extrapolation::Saturate,
//! );
//! let cna: Ratio = cna.evaluate((mach, altitude, xcg, alpha));
//! ```
//!
//! The values are kept on the heap: a table of the static coefficients is half a megabyte,
//! too much for the stack of the thread the model runs on.

use std::marker::PhantomData;

use retens::arch::simulation::NumericallySerializable;
use retens::builtin::math::interpolation::{
    Extrapolation, Grid, GridAxes, InterpolationMethod, interpnd,
};
use retens::builtin::physics::qty::vector::IsQuantity;
use retens::prelude::*;

/// A CSV file of numbers, with a header naming its columns.
#[derive(Clone, Debug)]
pub struct CsvTable {
    columns: Vec<String>,
    rows: Vec<Vec<Scalar>>,
}

#[allow(dead_code)]
impl CsvTable {
    /// Parses `text`: a header, then rows of as many numbers. Blank lines are skipped. It panics
    /// on a malformed file, naming the line.
    pub fn parse(text: &str) -> Self {
        let mut lines = text
            .lines()
            .enumerate()
            .filter(|(_, line)| !line.trim().is_empty());
        let (_, header) = lines.next().expect("The CSV file is empty");
        let columns: Vec<String> = header.split(',').map(|c| c.trim().to_owned()).collect();

        let rows = lines
            .map(|(number, line)| {
                let row: Vec<Scalar> = line
                    .split(',')
                    .map(|cell| {
                        cell.trim().parse().unwrap_or_else(|_| {
                            panic!("Line {}: {cell:?} is not a number", number + 1)
                        })
                    })
                    .collect();
                assert_eq!(
                    row.len(),
                    columns.len(),
                    "Line {}: {} values for {} columns",
                    number + 1,
                    row.len(),
                    columns.len()
                );
                row
            })
            .collect();

        Self { columns, rows }
    }

    /// The names of the columns, in order.
    pub fn columns(&self) -> &[String] {
        &self.columns
    }

    /// The number of rows, without the header.
    pub fn len(&self) -> usize {
        self.rows.len()
    }

    pub fn is_empty(&self) -> bool {
        self.rows.is_empty()
    }

    /// All the `N` values of `column` in the unit `U`, in the order of the rows, as a
    /// one-dimensional table, e.g. a time history, gives them to
    /// [`interp1d`](retens::builtin::math::interpolation::interp1d). It panics if there are
    /// not `N` rows.
    pub fn column<U: Unit, const N: usize>(&self, column: &str) -> UVector<U::Quantity, N> {
        assert_eq!(
            self.rows.len(),
            N,
            "The table has {} rows, not {N}",
            self.rows.len()
        );
        let index = self.index(column);
        let base: Vec<Scalar> = self
            .rows
            .iter()
            .map(|row| to_base::<U>(row[index]))
            .collect();
        NumericallySerializable::from_arr(&base)
    }

    /// The coordinates of the nodes along the grid `axes`, as
    /// [`GriddedInterpolant`](retens::builtin::math::interpolation::GriddedInterpolant) and
    /// [`interpnd`] take them. It panics if an axis does not have as many distinct values as
    /// it says.
    pub fn axes<C: ColumnAxes>(&self, axes: C) -> C::Axes {
        axes.read(self)
    }

    /// The values of `column` in the unit `U` at the nodes of the grid along `axes`, as nested
    /// arrays, the outermost along the first axis: the value at the node `(xᵢ, yⱼ)` is
    /// `values[i][j]`. The rows can be in any order. It panics if a node is missing or repeated.
    pub fn grid<U: Unit, C: ColumnAxes>(&self, axes: C, column: &str) -> Box<Values<C, U>>
    where
        U::Quantity: IsQuantity,
        Values<C, U>: Nested<Value = U::Quantity>,
    {
        let axes: Vec<(usize, Vec<Scalar>)> = axes
            .names()
            .iter()
            .zip(Values::<C, U>::shape())
            .map(|(&name, n)| {
                let index = self.index(name);
                (index, self.nodes(index, name, n))
            })
            .collect();
        let len = Values::<C, U>::LEN;
        assert_eq!(
            self.rows.len(),
            len,
            "The table has {} rows, but its grid has {len} nodes",
            self.rows.len(),
        );

        let value = self.index(column);
        let mut values = vec![Scalar::NAN; len];
        let mut filled = vec![false; len];
        for row in &self.rows {
            // The flat index of the node, the last axis varying fastest
            let at = axes.iter().fold(0, |at, (index, nodes)| {
                let i = nodes
                    .binary_search_by(|node| node.total_cmp(&row[*index]))
                    .expect("Every coordinate is a node of its axis");
                at * nodes.len() + i
            });
            assert!(!filled[at], "The node {row:?} is repeated");
            filled[at] = true;
            values[at] = to_base::<U>(row[value]);
        }

        let values = values.into_boxed_slice();
        // SAFETY: `Nested` is sealed, and only implemented for quantities, which are
        // `repr(transparent)` over a `Scalar`, and for arrays of them, which are laid out
        // contiguously without padding. So the values have the size and the alignment of `LEN`
        // scalars in a row, as `values` has.
        unsafe { Box::from_raw(Box::into_raw(values).cast::<Values<C, U>>()) }
    }

    /// The lookup table of `column`, in the unit `U`, over the grid along `axes`, as
    /// [`axes`](Self::axes) and [`grid`](Self::grid) give them.
    pub fn table<U: Unit, C: ColumnAxes>(
        &self,
        axes: C,
        column: &str,
        method: InterpolationMethod,
        extrapolation: Extrapolation,
    ) -> LookupTable<C::Axes, Values<C, U>>
    where
        U::Quantity: IsQuantity,
        Values<C, U>: Nested<Value = U::Quantity>,
    {
        LookupTable {
            axes: self.axes(axes),
            values: self.grid::<U, C>(axes, column),
            method,
            extrapolation,
        }
    }

    /// The index of the column `name`.
    fn index(&self, name: &str) -> usize {
        self.columns
            .iter()
            .position(|c| c == name)
            .unwrap_or_else(|| panic!("No column {name:?}, only {:?}", self.columns))
    }

    /// The `n` distinct values of the column `index`, named `name`, ascending.
    fn nodes(&self, index: usize, name: &str, n: usize) -> Vec<Scalar> {
        let mut nodes: Vec<Scalar> = self.rows.iter().map(|row| row[index]).collect();
        nodes.sort_by(Scalar::total_cmp);
        nodes.dedup();
        assert_eq!(
            nodes.len(),
            n,
            "Axis {name:?} has {} distinct values, not {n}",
            nodes.len()
        );
        nodes
    }
}

/// The value `value` in the unit `U`, in the base units of the SI.
fn to_base<U: Unit>(value: Scalar) -> Scalar {
    (value + U::CONSTANT) * U::COEFFICIENT
}

/// An axis of a grid: the column of the coordinates of its `N` nodes, in the unit `U`.
pub struct AxisColumn<U, const N: usize> {
    name: &'static str,
    unit: PhantomData<U>,
}

impl<U, const N: usize> Clone for AxisColumn<U, N> {
    fn clone(&self) -> Self {
        *self
    }
}

impl<U, const N: usize> Copy for AxisColumn<U, N> {}

/// The axis of the `N` nodes whose coordinates are in the column `name`, in the unit `U`.
pub const fn axis<U: Unit, const N: usize>(name: &'static str) -> AxisColumn<U, N> {
    AxisColumn {
        name,
        unit: PhantomData,
    }
}

/// The axes of a grid, as a tuple of [`AxisColumn`]s, outermost first.
pub trait ColumnAxes: Copy {
    /// The coordinates of the nodes, as a tuple of vectors.
    type Axes: GridAxes;

    /// The names of the columns of the axes.
    fn names(&self) -> Vec<&'static str>;

    /// The coordinates of the nodes, the distinct values of each column, ascending.
    fn read(&self, csv: &CsvTable) -> Self::Axes;
}

/// The values of the quantity of `U` at the nodes of the grid along `C`, as nested arrays.
pub type Values<C, U> = <<C as ColumnAxes>::Axes as GridAxes>::Values<<U as Unit>::Quantity>;

macro_rules! column_axes {
    ($(($u:ident, $n:ident, $position:tt)),+) => {
        impl<$($u: Unit,)+ $(const $n: usize),+> ColumnAxes for ($(AxisColumn<$u, $n>,)+)
        where
            $($u::Quantity: IsQuantity,)+
        {
            type Axes = ($(UVector<$u::Quantity, $n>,)+);

            fn names(&self) -> Vec<&'static str> {
                vec![$(self.$position.name),+]
            }

            fn read(&self, csv: &CsvTable) -> Self::Axes {
                ($({
                    let AxisColumn { name, .. } = self.$position;
                    let base: Vec<Scalar> = csv
                        .nodes(csv.index(name), name, $n)
                        .into_iter()
                        .map(to_base::<$u>)
                        .collect();
                    NumericallySerializable::from_arr(&base)
                },)+)
            }
        }
    };
}

column_axes!((U0, N0, 0));
column_axes!((U0, N0, 0), (U1, N1, 1));
column_axes!((U0, N0, 0), (U1, N1, 1), (U2, N2, 2));
column_axes!((U0, N0, 0), (U1, N1, 1), (U2, N2, 2), (U3, N3, 3));
column_axes!(
    (U0, N0, 0),
    (U1, N1, 1),
    (U2, N2, 2),
    (U3, N3, 3),
    (U4, N4, 4)
);
column_axes!(
    (U0, N0, 0),
    (U1, N1, 1),
    (U2, N2, 2),
    (U3, N3, 3),
    (U4, N4, 4),
    (U5, N5, 5)
);

/// The values at the nodes of a grid, as nested arrays of `G`, on the heap, with the method to
/// interpolate them: a [`GriddedInterpolant`](retens::builtin::math::interpolation::GriddedInterpolant)
/// that does not copy its values.
#[derive(Clone, Debug)]
pub struct LookupTable<A, G> {
    axes: A,
    values: Box<G>,
    method: InterpolationMethod,
    extrapolation: Extrapolation,
}

#[allow(dead_code)]
impl<A, G> LookupTable<A, G>
where
    A: GridAxes<Values<G::Value> = G>,
    G: Grid,
{
    /// The interpolation at `point`, as [`interpnd`] gives it.
    pub fn evaluate(&self, point: A::Point) -> G::Value {
        interpnd(
            &self.axes,
            &*self.values,
            point,
            self.method,
            self.extrapolation,
        )
    }

    pub fn axes(&self) -> &A {
        &self.axes
    }

    pub fn values(&self) -> &G {
        &self.values
    }
}

/// Nested arrays of a quantity, the values at the nodes of a grid, with the layout of
/// [`LEN`](Self::LEN) scalars in a row.
///
/// # Safety
///
/// It is only implemented for quantities and for arrays of them: sealed, as
/// [`CsvTable::grid`] relies on its layout.
pub unsafe trait Nested: sealed::Sealed + Sized {
    /// The quantity at each node.
    type Value;
    /// The number of nodes.
    const LEN: usize;

    /// The number of nodes along each axis, outermost first.
    fn shape() -> Vec<usize>;
}

unsafe impl<D, K> Nested for Quantity<D, K> {
    type Value = Self;
    const LEN: usize = 1;

    fn shape() -> Vec<usize> {
        Vec::new()
    }
}

unsafe impl<G: Nested, const N: usize> Nested for [G; N] {
    type Value = G::Value;
    const LEN: usize = N * G::LEN;

    fn shape() -> Vec<usize> {
        let mut shape = vec![N];
        shape.extend(G::shape());
        shape
    }
}

mod sealed {
    use retens::prelude::Quantity;

    pub trait Sealed {}
    impl<D, K> Sealed for Quantity<D, K> {}
    impl<G: Sealed, const N: usize> Sealed for [G; N] {}
}

#[cfg(test)]
mod tests {
    use retens::si::{angle::degree, force::newton, length::meter, ratio::ratio, time::second};

    use super::*;

    #[test]
    fn grid_from_shuffled_rows() {
        // f = 10 x + y over x in {1, 2, 3} and y in {0°, 10°}, rows out of order
        let csv = CsvTable::parse(
            "x_m,y_deg,f\n\
             2,10,30\n1,0,10\n3,0,30\n\n1,10,20\n3,10,40\n2,0,20\n",
        );
        let axes = (axis::<meter, 3>("x_m"), axis::<degree, 2>("y_deg"));
        assert_eq!(csv.axes(axes).1[1], q!(angle: 10.0 degree));

        let values = csv.grid::<ratio, _>(axes, "f");
        assert_eq!(values[2][1], r!(40.0));
        assert_eq!(values[0][0], r!(10.0));

        let table = csv.table::<ratio, _>(
            axes,
            "f",
            InterpolationMethod::Linear,
            Extrapolation::Saturate,
        );
        let at = table.evaluate((q!(length: 1.5 meter), q!(angle: 5.0 degree)));
        assert!((at.value - 20.0).abs() < 1e-12);
        // Clamped at the edges
        let at = table.evaluate((q!(length: 9.0 meter), q!(angle: 90.0 degree)));
        assert!((at.value - 40.0).abs() < 1e-12);
    }

    #[test]
    #[should_panic(expected = "repeated")]
    fn repeated_node() {
        // As many rows as nodes, but (1, 0) twice and (2, 0) missing
        let csv = CsvTable::parse("x,y,f\n1,0,0\n1,0,0\n2,1,0\n1,1,0\n");
        csv.grid::<ratio, _>((axis::<ratio, 2>("x"), axis::<ratio, 2>("y")), "f");
    }

    #[test]
    #[should_panic(expected = "distinct values")]
    fn wrong_axis_length() {
        let csv = CsvTable::parse("x,f\n1,0\n2,0\n");
        csv.grid::<ratio, _>((axis::<ratio, 3>("x"),), "f");
    }

    #[test]
    fn borealis_tables() {
        let csv = CsvTable::parse(include_str!("../data/static.csv"));
        let axes = (
            axis::<ratio, 20>("mach"),
            axis::<meter, 5>("alt_m"),
            axis::<meter, 6>("xcg_m"),
            axis::<degree, 5>("phi_deg"),
            axis::<degree, 19>("alpha_deg"),
        );
        let cn = csv.table::<ratio, _>(
            axes,
            "CN",
            InterpolationMethod::Linear,
            Extrapolation::Saturate,
        );
        // The first row of the file, at a node
        let at = cn.evaluate((
            r!(0.05),
            q!(length: 0.0 meter),
            q!(length: 1.1 meter),
            q!(angle: 0.0 degree),
            q!(angle: -30.0 degree),
        ));
        assert!((at.value - -10.628).abs() < 1e-12);

        let mass = CsvTable::parse(include_str!("../data/mass_properties.csv"));
        let t = mass.column::<second, 120>("t_s");
        let thrust = mass.column::<newton, 120>("thrust_N");
        assert_eq!(t[0], q!(time: 0.0 second));
        assert_eq!(thrust[1], q!(force: 602.673 newton));
    }
}
