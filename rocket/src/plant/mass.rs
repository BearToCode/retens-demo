use std::sync::LazyLock;

use retens::{
    builtin::{
        math::interpolation::{Extrapolation, InterpolationMethod},
        physics::qty::vector::IsQuantity,
    },
    prelude::*,
    si::{
        force::newton, length::meter, mass::kilogram, mass_rate::kilogram_per_second,
        moment_of_inertia::kilogram_square_meter, time::second,
    },
};

use crate::lookup::{self, AxisColumn, CsvTable, LookupTable, Nested, Values};

type MassLookupTableAxes = (AxisColumn<second, 120>,);
type MassLookupTable<T> = LookupTable<(UVector<Time, 120>,), [T; 120]>;

const MASS_TABLE_AXES: MassLookupTableAxes = (lookup::axis::<second, 120>("t_s"),);
pub static MASS_LOOKUP_TABLE: LazyLock<MassLookupTables> = LazyLock::new(|| {
    let csv = CsvTable::parse(include_str!("../../data/mass_properties.csv"));
    MassLookupTables::new(&csv)
});

fn mass_lookup_table<U: Unit>(
    csv: &CsvTable,
    column: &'static str,
) -> MassLookupTable<<U as retens::prelude::Unit>::Quantity>
where
    U::Quantity: IsQuantity,
    Values<MassLookupTableAxes, U>: Nested<Value = U::Quantity>,
{
    csv.table::<U, _>(
        MASS_TABLE_AXES,
        column,
        InterpolationMethod::Linear,
        Extrapolation::Saturate,
    )
}

/// Tabulated mass, inertia, thrust, and mass flow properties.
#[derive(Debug, Clone)]
#[allow(dead_code)]
pub struct MassLookupTables {
    thrust: MassLookupTable<Force>,
    m_dot: MassLookupTable<MassRate>,
    m_prop: MassLookupTable<Mass>,
    mass: MassLookupTable<Mass>,
    x_cg: MassLookupTable<Length>,
    inertia_xx: MassLookupTable<MomentOfInertia>,
    inertia_yy: MassLookupTable<MomentOfInertia>,
    inertia_zz: MassLookupTable<MomentOfInertia>,
}

#[allow(dead_code)]
impl MassLookupTables {
    pub fn new(csv: &CsvTable) -> Self {
        let thrust = mass_lookup_table::<newton>(csv, "thrust_N");
        let m_dot = mass_lookup_table::<kilogram_per_second>(csv, "mdot_kg_s");
        let m_prop = mass_lookup_table::<kilogram>(csv, "m_prop_kg");
        let mass = mass_lookup_table::<kilogram>(csv, "mass_kg");
        let x_cg = mass_lookup_table::<meter>(csv, "xcg_m");
        let inertia_xx = mass_lookup_table::<kilogram_square_meter>(csv, "Ixx_kgm2");
        let inertia_yy = mass_lookup_table::<kilogram_square_meter>(csv, "Iyy_kgm2");
        let inertia_zz = mass_lookup_table::<kilogram_square_meter>(csv, "Izz_kgm2");

        Self {
            thrust,
            m_dot,
            m_prop,
            mass,
            x_cg,
            inertia_xx,
            inertia_yy,
            inertia_zz,
        }
    }

    pub fn thrust(&self, burn_time: Time) -> Force {
        self.thrust.evaluate((burn_time,))
    }
    pub fn m_dot(&self, burn_time: Time) -> MassRate {
        self.m_dot.evaluate((burn_time,))
    }
    pub fn m_prop(&self, burn_time: Time) -> Mass {
        self.m_prop.evaluate((burn_time,))
    }
    pub fn x_cg(&self, burn_time: Time) -> Length {
        self.x_cg.evaluate((burn_time,))
    }
    pub fn mass(&self, burn_time: Time) -> Mass {
        self.mass.evaluate((burn_time,))
    }
    pub fn inertia(&self, burn_time: Time) -> Uniform<MomentOfInertia, 3, 3> {
        let inertia_xx = self.inertia_xx.evaluate((burn_time,));
        let inertia_yy = self.inertia_yy.evaluate((burn_time,));
        let inertia_zz = self.inertia_zz.evaluate((burn_time,));

        Uniform::from_diagonal(&UVector3::new(inertia_xx, inertia_yy, inertia_zz))
    }
}
