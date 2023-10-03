use gmath::vec3::{vec3, Vec3};
use std::fs::File;
use std::io::{self, BufRead};
use std::path::Path;

fn read_lines<P>(filename: P) -> io::Result<io::Lines<io::BufReader<File>>>
where
    P: AsRef<Path>,
{
    let file = File::open(filename)?;
    Ok(io::BufReader::new(file).lines())
}

pub fn obj_to_facelist(filename: &str) -> (Vec<Vec3<f64>>, Vec<Vec<usize>>) {
    let mut verts = Vec::new();
    let mut faces = Vec::new();

    if let Ok(lines) = read_lines(filename) {
        // Consumes the iterator, returns an (Optional) String
        for line in lines {
            if let Ok(l) = line {
                let parts: Vec<_> = l.split(" ").collect();
                match parts[0] {
                    "v" => {
                        let x = parts[1].parse().unwrap();
                        let y = parts[2].parse().unwrap();
                        let z = parts[3].parse().unwrap();
                        verts.push(vec3(x, y, z));
                    }
                    "f" => faces.push(Vec::from_iter(
                        parts.iter().skip(1).map(|s| s.parse::<usize>().unwrap() - 1),
                    )),
                    _ => (),
                }
            }
        }
    }

    (verts, faces)
}
