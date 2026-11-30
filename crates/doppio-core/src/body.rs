/// A solar-system body or spacecraft identified by its NAIF integer id.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Body(pub i32);

impl Body {
    pub const SSB: Body = Body(0);
    pub const MERCURY_BARYCENTER: Body = Body(1);
    pub const VENUS_BARYCENTER: Body = Body(2);
    pub const EMB: Body = Body(3);
    pub const MARS_BARYCENTER: Body = Body(4);
    pub const JUPITER_BARYCENTER: Body = Body(5);
    pub const SATURN_BARYCENTER: Body = Body(6);
    pub const URANUS_BARYCENTER: Body = Body(7);
    pub const NEPTUNE_BARYCENTER: Body = Body(8);
    pub const PLUTO_BARYCENTER: Body = Body(9);
    pub const SUN: Body = Body(10);
    pub const MERCURY: Body = Body(199);
    pub const VENUS: Body = Body(299);
    pub const MOON: Body = Body(301);
    pub const EARTH: Body = Body(399);
    pub const MARS: Body = Body(499);
    pub const PHOBOS: Body = Body(401);
    pub const DEIMOS: Body = Body(402);
    pub const JUPITER: Body = Body(599);
    pub const SATURN: Body = Body(699);
    // spacecraft
    pub const MEX: Body = Body(-41);
    pub const VEX: Body = Body(-248);
    pub const JUICE: Body = Body(-28);
    pub const MPO: Body = Body(-121);
    pub const TGO: Body = Body(-143);
    pub const ROSETTA: Body = Body(-226);

    /// Bodies whose gravity enters light-time (Shapiro) and proper-time terms by default.
    pub const GRAVITATING: [Body; 11] = [
        Body::SUN,
        Body::MERCURY_BARYCENTER,
        Body::VENUS_BARYCENTER,
        Body::EARTH,
        Body::MOON,
        Body::MARS_BARYCENTER,
        Body::JUPITER_BARYCENTER,
        Body::SATURN_BARYCENTER,
        Body::URANUS_BARYCENTER,
        Body::NEPTUNE_BARYCENTER,
        Body::PLUTO_BARYCENTER,
    ];
}

impl std::fmt::Display for Body {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let name = match self.0 {
            0 => "SSB",
            1 => "Mercury barycenter",
            2 => "Venus barycenter",
            3 => "Earth-Moon barycenter",
            4 => "Mars barycenter",
            5 => "Jupiter barycenter",
            6 => "Saturn barycenter",
            7 => "Uranus barycenter",
            8 => "Neptune barycenter",
            9 => "Pluto barycenter",
            10 => "Sun",
            199 => "Mercury",
            299 => "Venus",
            301 => "Moon",
            399 => "Earth",
            401 => "Phobos",
            499 => "Mars",
            599 => "Jupiter",
            699 => "Saturn",
            -41 => "Mars Express",
            -248 => "Venus Express",
            -28 => "JUICE",
            id => return write!(f, "NAIF {id}"),
        };
        f.write_str(name)
    }
}
