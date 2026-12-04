use std::f64::consts::PI;

use retens::{
    builtin::math::linalg::{norm, transpose},
    prelude::*,
    si::area::square_meter,
};
use retens_aerospace::aero::{
    atmosphere::{AtmosphereISA, AtmosphereModel},
    flight::{alpha_beta, dynamic_pressure, mach_number},
};

pub const REFERENCE_LENGTH: Length = q!(length: 0.1 meter);
pub const REFERENCE_AREA: Area =
    Area::new::<square_meter>(REFERENCE_LENGTH.value * REFERENCE_LENGTH.value * PI / 4.0);

mod static_coefficients {
    use std::sync::LazyLock;

    use retens::{
        builtin::{
            math::interpolation::{Extrapolation, InterpolationMethod},
            physics::qty::vector::IsQuantity,
        },
        prelude::*,
        si::{angle::degree, length::meter, ratio::ratio},
    };

    use crate::lookup::{self, AxisColumn, CsvTable, LookupTable, Nested, Values};

    const MACH_AXIS_LENGTH: usize = 20;
    const ALT_AXIS_LENGTH: usize = 5;
    const XCG_AXIS_LENGTH: usize = 6;
    const PHI_AXIS_LENGTH: usize = 5;
    const ALPHA_AXIS_LENGTH: usize = 19;

    type Axes = (
        AxisColumn<ratio, MACH_AXIS_LENGTH>,
        AxisColumn<meter, ALT_AXIS_LENGTH>,
        AxisColumn<meter, XCG_AXIS_LENGTH>,
        AxisColumn<degree, PHI_AXIS_LENGTH>,
        AxisColumn<degree, ALPHA_AXIS_LENGTH>,
    );
    type Table<T> = LookupTable<
        (
            UVector<Ratio, MACH_AXIS_LENGTH>,
            UVector<Length, ALT_AXIS_LENGTH>,
            UVector<Length, XCG_AXIS_LENGTH>,
            UVector<Angle, PHI_AXIS_LENGTH>,
            UVector<Angle, ALPHA_AXIS_LENGTH>,
        ),
        [[[[[T; ALPHA_AXIS_LENGTH]; PHI_AXIS_LENGTH]; XCG_AXIS_LENGTH]; ALT_AXIS_LENGTH];
            MACH_AXIS_LENGTH],
    >;

    const AXES: Axes = (
        lookup::axis::<ratio, MACH_AXIS_LENGTH>("mach"),
        lookup::axis::<meter, ALT_AXIS_LENGTH>("alt_m"),
        lookup::axis::<meter, XCG_AXIS_LENGTH>("xcg_m"),
        lookup::axis::<degree, PHI_AXIS_LENGTH>("phi_deg"),
        lookup::axis::<degree, ALPHA_AXIS_LENGTH>("alpha_deg"),
    );

    #[derive(Debug, Clone)]
    pub struct Tables {
        pub cn: Table<Ratio>,
        pub cm: Table<Ratio>,
        // pub ca: Table<Ratio>,
        pub cy: Table<Ratio>,
        pub cln: Table<Ratio>,
        pub cll: Table<Ratio>,
    }

    fn lookup_table<U: Unit>(
        csv: &CsvTable,
        column: &'static str,
    ) -> Table<<U as retens::prelude::Unit>::Quantity>
    where
        U::Quantity: IsQuantity,
        Values<Axes, U>: Nested<Value = U::Quantity>,
    {
        csv.table::<U, _>(
            AXES,
            column,
            InterpolationMethod::Linear,
            Extrapolation::Saturate,
        )
    }

    pub static TABLES: LazyLock<Tables> = LazyLock::new(|| {
        let csv = CsvTable::parse(include_str!("../../data/static.csv"));
        Tables {
            cn: lookup_table::<ratio>(&csv, "CN"),
            cm: lookup_table::<ratio>(&csv, "CM"),
            // ca: lookup_table::<ratio>(&csv, "CA"),
            cy: lookup_table::<ratio>(&csv, "CY"),
            cln: lookup_table::<ratio>(&csv, "CLN"),
            cll: lookup_table::<ratio>(&csv, "CLL"),
        }
    });
}

mod axial_power {
    use std::sync::LazyLock;

    use retens::{
        builtin::{
            math::interpolation::{Extrapolation, InterpolationMethod},
            physics::qty::vector::IsQuantity,
        },
        prelude::*,
        si::{angle::degree, length::meter, ratio::ratio},
    };

    use crate::lookup::{self, AxisColumn, CsvTable, LookupTable, Nested, Values};

    const MACH_AXIS_LENGTH: usize = 20;
    const ALT_AXIS_LENGTH: usize = 5;
    const ALPHA_AXIS_LENGTH: usize = 19;

    type Axes = (
        AxisColumn<ratio, MACH_AXIS_LENGTH>,
        AxisColumn<meter, ALT_AXIS_LENGTH>,
        AxisColumn<degree, ALPHA_AXIS_LENGTH>,
    );
    type Table<T> = LookupTable<
        (
            UVector<Ratio, MACH_AXIS_LENGTH>,
            UVector<Length, ALT_AXIS_LENGTH>,
            UVector<Angle, ALPHA_AXIS_LENGTH>,
        ),
        [[[T; ALPHA_AXIS_LENGTH]; ALT_AXIS_LENGTH]; MACH_AXIS_LENGTH],
    >;

    const AXES: Axes = (
        lookup::axis::<ratio, MACH_AXIS_LENGTH>("mach"),
        lookup::axis::<meter, ALT_AXIS_LENGTH>("alt_m"),
        lookup::axis::<degree, ALPHA_AXIS_LENGTH>("alpha_deg"),
    );

    #[derive(Debug, Clone)]
    pub struct Tables {
        pub ca_coast: Table<Ratio>,
        pub ca_boost: Table<Ratio>,
        pub dca_boost: Table<Ratio>,
    }

    fn lookup_table<U: Unit>(
        csv: &CsvTable,
        column: &'static str,
    ) -> Table<<U as retens::prelude::Unit>::Quantity>
    where
        U::Quantity: IsQuantity,
        Values<Axes, U>: Nested<Value = U::Quantity>,
    {
        csv.table::<U, _>(
            AXES,
            column,
            InterpolationMethod::Linear,
            Extrapolation::Saturate,
        )
    }

    pub static TABLES: LazyLock<Tables> = LazyLock::new(|| {
        let csv = CsvTable::parse(include_str!("../../data/axial_power_on_off.csv"));
        Tables {
            ca_coast: lookup_table::<ratio>(&csv, "CA_coast"),
            ca_boost: lookup_table::<ratio>(&csv, "CA_boost"),
            dca_boost: lookup_table::<ratio>(&csv, "dCA_boost"),
        }
    });
}

mod dynamic_derivatives {
    use std::sync::LazyLock;

    use retens::{
        builtin::{
            math::interpolation::{Extrapolation, InterpolationMethod},
            physics::qty::vector::IsQuantity,
        },
        prelude::*,
        si::{angle::degree, length::meter, ratio::ratio},
    };

    use crate::lookup::{self, AxisColumn, CsvTable, LookupTable, Nested, Values};

    const MACH_AXIS_LENGTH: usize = 20;
    const ALT_AXIS_LENGTH: usize = 5;
    const XCG_AXIS_LENGTH: usize = 6;
    const ALPHA_AXIS_LENGTH: usize = 19;

    type Axes = (
        AxisColumn<ratio, MACH_AXIS_LENGTH>,
        AxisColumn<meter, ALT_AXIS_LENGTH>,
        AxisColumn<meter, XCG_AXIS_LENGTH>,
        AxisColumn<degree, ALPHA_AXIS_LENGTH>,
    );
    type Table<T> = LookupTable<
        (
            UVector<Ratio, MACH_AXIS_LENGTH>,
            UVector<Length, ALT_AXIS_LENGTH>,
            UVector<Length, XCG_AXIS_LENGTH>,
            UVector<Angle, ALPHA_AXIS_LENGTH>,
        ),
        [[[[T; ALPHA_AXIS_LENGTH]; XCG_AXIS_LENGTH]; ALT_AXIS_LENGTH]; MACH_AXIS_LENGTH],
    >;

    const AXES: Axes = (
        lookup::axis::<ratio, MACH_AXIS_LENGTH>("mach"),
        lookup::axis::<meter, ALT_AXIS_LENGTH>("alt_m"),
        lookup::axis::<meter, XCG_AXIS_LENGTH>("xcg_m"),
        lookup::axis::<degree, ALPHA_AXIS_LENGTH>("alpha_deg"),
    );

    #[derive(Debug, Clone)]
    pub struct Tables {
        pub cnq: Table<Ratio>,
        pub cmq: Table<Ratio>,
        pub caq: Table<Ratio>,
        pub cnad: Table<Ratio>,
        pub cmad: Table<Ratio>,
        pub cyr: Table<Ratio>,
        pub clnr: Table<Ratio>,
        pub cllr: Table<Ratio>,
        pub cyp: Table<Ratio>,
        pub clnp: Table<Ratio>,
        pub cllp: Table<Ratio>,
    }

    fn lookup_table<U: Unit>(
        csv: &CsvTable,
        column: &'static str,
    ) -> Table<<U as retens::prelude::Unit>::Quantity>
    where
        U::Quantity: IsQuantity,
        Values<Axes, U>: Nested<Value = U::Quantity>,
    {
        csv.table::<U, _>(
            AXES,
            column,
            InterpolationMethod::Linear,
            Extrapolation::Saturate,
        )
    }

    pub static TABLES: LazyLock<Tables> = LazyLock::new(|| {
        let csv = CsvTable::parse(include_str!("../../data/dynamic_derivatives.csv"));
        Tables {
            cnq: lookup_table::<ratio>(&csv, "CNQ_per_rad"),
            cmq: lookup_table::<ratio>(&csv, "CMQ_per_rad"),
            caq: lookup_table::<ratio>(&csv, "CAQ_per_rad"),
            cnad: lookup_table::<ratio>(&csv, "CNAD_per_rad"),
            cmad: lookup_table::<ratio>(&csv, "CMAD_per_rad"),
            cyr: lookup_table::<ratio>(&csv, "CYR_per_rad"),
            clnr: lookup_table::<ratio>(&csv, "CLNR_per_rad"),
            cllr: lookup_table::<ratio>(&csv, "CLLR_per_rad"),
            cyp: lookup_table::<ratio>(&csv, "CYP_per_rad"),
            clnp: lookup_table::<ratio>(&csv, "CLNP_per_rad"),
            cllp: lookup_table::<ratio>(&csv, "CLLP_per_rad"),
        }
    });
}

#[allow(dead_code)]
pub struct AerodynamicData {
    pub dyn_pressure: Pressure,
    pub mach: Ratio,
    pub airspeed: Velocity,
    pub aoa_tot: Angle,

    pub roll: Angle,
    pub pitch: Angle,
    pub yaw: Angle,

    pub roll_rate: AngularVelocity,
    pub pitch_rate: AngularVelocity,
    pub yaw_rate: AngularVelocity,

    /// Normal force coefficient
    pub cn: Ratio,
    /// Pitching moment coefficient
    pub cm: Ratio,
    /// Axial force coefficient during coast phase
    pub ca_coast: Ratio,
    /// Axial force coefficient during boost phase
    pub ca_boost: Ratio,
    /// Derivative of axial force coefficient during boost phase
    pub dca_boost: Ratio,
    /// Side force coefficient
    pub cy: Ratio,
    /// Yawing moment coefficient
    pub cln: Ratio,
    /// Rolling moment coefficient
    pub cll: Ratio,

    /// Normal force coefficient derivative wrt pitch rate
    pub cnq: Ratio,
    /// Pitching moment coefficient derivative wrt pitch rate
    pub cmq: Ratio,
    /// Axial force coefficient derivative wrt pitch rate
    pub caq: Ratio,
    /// Normal force coefficient derivative wrt angle of attack rate
    pub cnad: Ratio,
    /// Pitching moment coefficient derivative wrt angle of attack rate
    pub cmad: Ratio,
    /// Side force coefficient derivative wrt yaw rate
    pub cyr: Ratio,
    /// Yawing moment coefficient derivative wrt yaw rate
    pub clnr: Ratio,
    /// Rolling moment coefficient derivative wrt yaw rate
    pub cllr: Ratio,
    /// Side force coefficient derivative wrt roll rate
    pub cyp: Ratio,
    /// Yawing moment coefficient derivative wrt roll rate
    pub clnp: Ratio,
    /// Rolling moment coefficient derivative wrt roll rate
    pub cllp: Ratio,
}

/// The period of the aerodynamics in the aero roll angle. The rocket has three fins, so they
/// repeat every 120°, and are mirror symmetric about 0° and 60°: the static table covers 0° to
/// 60°, and any other angle folds into that range.
const ROLL_PERIOD: Angle = q!(angle: 120.0 degree);

/// The aero roll angle `roll` folded into the 0° to 60° of the static table, and whether the
/// fold mirrors the flow.
fn fold_roll(roll: Angle) -> (Angle, bool) {
    let period = ROLL_PERIOD.value;
    let folded = roll.value.rem_euclid(period);
    if folded > period / 2.0 {
        (Angle::from_base(period - folded), true)
    } else {
        (Angle::from_base(folded), false)
    }
}

/// The transverse components `(y, z)` of a body vector, in the axes of the flow at the aero roll
/// angle `roll`: the second along the crossflow, the first across it.
fn to_flow((y, z): (Ratio, Ratio), roll: Angle) -> (Ratio, Ratio) {
    let (sin, cos) = roll.sin_cos();
    (cos * y - sin * z, sin * y + cos * z)
}

/// The inverse of [`to_flow`]: the body components of a vector given in the axes of the flow.
fn from_flow((y, z): (Ratio, Ratio), roll: Angle) -> (Ratio, Ratio) {
    let (sin, cos) = roll.sin_cos();
    (cos * y + sin * z, -sin * y + cos * z)
}

/// The static coefficients that depend on the aero roll angle, in body axes.
#[derive(Clone, Copy, Debug, PartialEq)]
struct RollCoefficients {
    cn: Ratio,
    cy: Ratio,
    cm: Ratio,
    cln: Ratio,
    cll: Ratio,
}

impl RollCoefficients {
    /// The coefficients at any aero roll angle `roll`, from the table at its fold.
    ///
    /// The table gives them in body axes for a flow at the folded angle. In the axes of the flow
    /// they are the same at the actual angle, but for a mirrored fold, which flips the side
    /// force across the crossflow plane, the moment about the crossflow and the rolling moment.
    /// So they are turned into the axes of the flow at the folded angle, mirrored if need be,
    /// and turned back into body axes at the actual angle.
    fn evaluate(mach: Ratio, alt: Length, x_cg: Length, roll: Angle, aoa_tot: Angle) -> Self {
        let (folded, mirrored) = fold_roll(roll);
        let point = (mach, alt, x_cg, folded, aoa_tot);
        let tables = &*static_coefficients::TABLES;
        let (cn, cy) = (tables.cn.evaluate(point), tables.cy.evaluate(point));
        let (cm, cln) = (tables.cm.evaluate(point), tables.cln.evaluate(point));
        let cll = tables.cll.evaluate(point);

        // The transverse force (CY, -CN) and moment (CM, CLN), in the axes of the flow
        let (mut side, cross) = to_flow((cy, -cn), folded);
        let (pitch, mut twist) = to_flow((cm, cln), folded);
        let mut cll = cll;
        if mirrored {
            side = -side;
            twist = -twist;
            cll = -cll;
        }

        let (cy, minus_cn) = from_flow((side, cross), roll);
        let (cm, cln) = from_flow((pitch, twist), roll);
        Self {
            cn: -minus_cn,
            cy,
            cm,
            cln,
            cll,
        }
    }
}

#[retens_api]
pub fn aero(
    sim: &Simulation,
    p: UVector3<Length>,
    v: UVector3<Velocity>,
    q: UVector4<Ratio>,
    omega: UVector3<AngularVelocity>,
    x_cg: Length,
) -> AerodynamicData {
    let body_to_ned = {
        let quat = q.as_quaternion(QuaternionOrder::default());
        let rotation = quat.to_rotation_matrix();
        QRotation3::from(rotation)
    };

    // Atmospheric properties
    let alt = -p.z();
    let atm = AtmosphereISA;
    let density = atm.density(alt);
    let speed_of_sound = atm.speed_of_sound(alt);

    // Aerodynamics properties
    let v_body = transpose(&body_to_ned) * v;
    let mach = mach_number(&v_body, speed_of_sound);
    let dyn_pressure = dynamic_pressure(&v_body, density);
    let airspeed = norm(&v_body);

    // The angles of the airflow on the body, undefined at rest
    let (aoa_tot, roll, pitch, yaw) = if airspeed > q!(velocity: 0.1 meter_per_second) {
        // Angle of attack in the pitch plane, and sideslip in the yaw plane
        let (alpha, beta) = alpha_beta(&v_body);
        (
            (v_body.x() / airspeed).acos(),
            v_body.y().atan2(v_body.z()),
            alpha,
            beta,
        )
    } else {
        (Angle::ZERO, Angle::ZERO, Angle::ZERO, Angle::ZERO)
    };

    // Body angular rates
    let roll_rate = omega.x();
    let pitch_rate = omega.y();
    let yaw_rate = omega.z();

    // Static coefficients
    let ca_coast = axial_power::TABLES.ca_coast.evaluate((mach, alt, aoa_tot));
    let ca_boost = axial_power::TABLES.ca_boost.evaluate((mach, alt, aoa_tot));
    let dca_boost = axial_power::TABLES.dca_boost.evaluate((mach, alt, aoa_tot));

    // The table covers aero roll angles of 0° to 60° only, which the others fold into
    let RollCoefficients {
        cn,
        cy,
        cm,
        cln,
        cll,
    } = RollCoefficients::evaluate(mach, alt, x_cg, roll, aoa_tot);

    let cnq = dynamic_derivatives::TABLES
        .cnq
        .evaluate((mach, alt, x_cg, aoa_tot));
    let cmq = dynamic_derivatives::TABLES
        .cmq
        .evaluate((mach, alt, x_cg, aoa_tot));
    let caq = dynamic_derivatives::TABLES
        .caq
        .evaluate((mach, alt, x_cg, aoa_tot));
    let cnad = dynamic_derivatives::TABLES
        .cnad
        .evaluate((mach, alt, x_cg, aoa_tot));
    let cmad = dynamic_derivatives::TABLES
        .cmad
        .evaluate((mach, alt, x_cg, aoa_tot));
    let cyr = dynamic_derivatives::TABLES
        .cyr
        .evaluate((mach, alt, x_cg, aoa_tot));
    let clnr = dynamic_derivatives::TABLES
        .clnr
        .evaluate((mach, alt, x_cg, aoa_tot));
    let cllr = dynamic_derivatives::TABLES
        .cllr
        .evaluate((mach, alt, x_cg, aoa_tot));
    let cyp = dynamic_derivatives::TABLES
        .cyp
        .evaluate((mach, alt, x_cg, aoa_tot));
    let clnp = dynamic_derivatives::TABLES
        .clnp
        .evaluate((mach, alt, x_cg, aoa_tot));
    let cllp = dynamic_derivatives::TABLES
        .cllp
        .evaluate((mach, alt, x_cg, aoa_tot));

    record!("dyn_pressure", dyn_pressure);
    record!("mach", mach);
    record!("airspeed", airspeed);
    record!("aoa_tot", aoa_tot);
    record!("roll", roll);
    record!("pitch", pitch);
    record!("yaw", yaw);
    record!("cn", cn);
    record!("cm", cm);
    record!("ca_coast", ca_coast);
    record!("ca_boost", ca_boost);
    record!("dca_boost", dca_boost);
    record!("cy", cy);
    record!("cln", cln);
    record!("cll", cll);
    record!("cnq", cnq);
    record!("cmq", cmq);
    record!("caq", caq);
    record!("cnad", cnad);
    record!("cmad", cmad);
    record!("cyr", cyr);
    record!("clnr", clnr);
    record!("cllr", cllr);
    record!("cyp", cyp);
    record!("clnp", clnp);
    record!("cllp", cllp);

    AerodynamicData {
        dyn_pressure,
        mach,
        airspeed,
        aoa_tot,
        roll,
        pitch,
        yaw,
        roll_rate,
        pitch_rate,
        yaw_rate,
        cn,
        cm,
        ca_coast,
        ca_boost,
        dca_boost,
        cy,
        cln,
        cll,
        cnq,
        cmq,
        caq,
        cnad,
        cmad,
        cyr,
        clnr,
        cllr,
        cyp,
        clnp,
        cllp,
    }
}
